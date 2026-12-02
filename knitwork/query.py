from operator import index

import mrich
import logging
from mrich import print

import json
import time
import asyncio
from rdkit.Chem import MolFromSmiles
from neo4j import GraphDatabase, AsyncGraphDatabase, Query
from neo4j.exceptions import Neo4jError

from .config import CONFIG
from .tools import load_sig_factory, calc_pharm_fp


def check_config():
    graph_vars = ["GRAPH_LOCATION", "GRAPH_USERNAME", "GRAPH_PASSWORD", "GRAPH_MAX_CONNECTION_POOL"]
    missing = []
    for var in graph_vars:
        if var not in CONFIG:
            missing.append(var)
    if missing:
        mrich.error("Configuration missing:", missing)
        raise ValueError(f"Configuration missing: {missing}")


_driver = None
def get_driver():
    global _driver
    if not _driver:
        check_config()
        _driver = GraphDatabase.driver(
            CONFIG["GRAPH_LOCATION"],
            auth=(CONFIG["GRAPH_USERNAME"], CONFIG["GRAPH_PASSWORD"]),
            max_connection_pool_size=CONFIG["GRAPH_MAX_CONNECTION_POOL"],
        )
    return _driver


_adriver = None
async def aget_driver():
    global _adriver
    if not _adriver:
        check_config()
        _adriver = AsyncGraphDatabase.driver(
            CONFIG["GRAPH_LOCATION"],
            auth=(CONFIG["GRAPH_USERNAME"], CONFIG["GRAPH_PASSWORD"]),
            max_connection_pool_size=CONFIG["GRAPH_MAX_CONNECTION_POOL"],
        )
    return _adriver


async def arun_query(query, timeout=None):
    driver = await aget_driver()
    async with driver.session() as session:
        if timeout:
            result = await session.run(Query(query, timeout=timeout))
        else:
            result = await session.run(Query(query))
        records = [record async for record in result]
        return records


def run_query(query, timeout=None):
    driver = get_driver()
    with driver.session() as session:
        if timeout:
            result = session.run(Query(query), timeout=timeout)
        else:
            result = session.run(Query(query))
        records = [record for record in result]
        return records


def close_driver():
    global _driver
    if _driver is not None:
        _driver.close()
        _driver = None


async def close_adriver():
    global _adriver
    if _adriver is not None:
        await _adriver.close()
        _adriver = None


async def aget_subnodes(
    smiles: str,
    num_hops: int = CONFIG["FRAGMENT_NHOPS_SUBNODES"],
    terminal_nodes: bool = CONFIG["FRAGMENT_TERMINAL_SUBNODES"],
    progress=None,
    task=None,
    timeout=None,
):
    """
    Get subnodes for a given node (retrieve using SMILES)

    :param smiles: SMILES string for node to retrieve subnodes
    :param terminal_subnodes: whether to only return 'terminal' subnodes (can't be broken down further)
    :return: list of unique subnode SMILES
    """

    query = """
            MATCH (a:F2 {smiles: '%(smiles)s'})-[e:FRAG*0..%(num_hops)d]->(f:F2)
            WHERE NOT f.smiles CONTAINS '.'
            """ % {
                "smiles": smiles,
                "num_hops": num_hops,
            }

    if terminal_nodes:
        query = query + " WHERE NOT ()-[:FRAG]-(f)-[:FRAG]->()"

    query = query + " RETURN DISTINCT f"

    records = await arun_query(query, timeout=timeout)
    subnodes = [record["f"]["smiles"] for record in records]

    if progress:
        progress.update(task, advance=1)

    return set(subnodes)


async def aget_synthons(
    smiles: str,
    num_hops: int = CONFIG["FRAGMENT_NHOPS_SYNTHONS"],
    terminal_nodes: bool = CONFIG["FRAGMENT_TERMINAL_SYNTHONS"],
    progress=None,
    task=None,
    timeout=None,
):
    """
    Get constituent synthons (compounds added or removed during transformation) for a given node SMILES.
    [Xe] denotes the attachment point.

    :param smiles: SMILES string of node to retrieve synthons
    :param terminal_synthons: whether to return 'terminal' synthons, i.e. can't be broken down more
    :return: list of constituent synthon SMILES strings
    """

    query = """
            MATCH (a:F2 {smiles: '%(smiles)s'})-[e:FRAG*0..%(num_hops)d]->(b:F2)
            """ % {
                "smiles": smiles,
                "num_hops": num_hops,
            }

    if terminal_nodes:
        query = query + " WHERE NOT ()-[:FRAG]-(b)-[:FRAG]->()"

    query = query + " RETURN e[-1] AS edge"

    records = await arun_query(query, timeout=timeout)
    edges = [edge for record in records if (edge := record["edge"])]

    synthons = set()

    for edge in edges:
        for p in ["prop_synthon", "prop_core"]:
            i = edge[p]
            if not i:
                continue

            if i.count("Xe") != 1:
                continue

            synthons.add(i)

    if progress:
        progress.update(task, advance=1)

    return synthons


async def aget_r_groups(
    smiles: str,
    num_hops: int = CONFIG["FRAGMENT_NHOPS_SYNTHONS"],
    progress=None,
    task=None,
    timeout=None,
):

    query = """
            MATCH (a:F2 {smiles: '%(smiles)s'})-[e:FRAG*0..%(num_hops)d]->(b:F2)
            WHERE NOT ()-[:FRAG]-(b)-[:FRAG]->()
            AND e[-1].prop_synthon contains '[Xe]'
            AND NOT e[-1].prop_synthon=e[-2].prop_synthon
            RETURN e[-1].prop_synthon AS synthon, e[-2].prop_synthon AS r_group;
            """ % {
                "smiles": smiles,
                "num_hops": num_hops,
            }

    records = await arun_query(query, timeout=timeout)
    results = []
    for record in records:
        results.append((record["synthon"], record["r_group"]))

    if progress:
        progress.update(task, advance=1)

    return results


def get_pure_expansions(
    smiles: str,
    synthon: str,
    max_hops: int = CONFIG["KNITWORK_MAX_HOPS"],
    limit: int | None = CONFIG["KNITWORK_NLIMIT"],
    index: int | None = None,
    prevent_cylces: bool = CONFIG["KNITWORK_PREVENT_CYCLES"],
    min_results: int = CONFIG["KNITWORK_MIN_RESULTS"],
    timeout: float = CONFIG["KNITWORK_QUERY_TIMEOUT"],
    cache_dir=None,
    cached_only=False,
):

    num_hops = 0
    n_results = 0
    time_elapsed = 0.0
    t0 = time.time()
    
    logging.info(f"Starting pure expansion {index} {smiles} {synthon}")

    if cache_dir:
        cache_file = cache_dir / f"pure_{smiles}_{synthon}_{max_hops}.json"
        if cache_file.exists():
            logging.info(f"Using cache {index} {smiles} {synthon}")
            return json.load(open(cache_file, "rt"))
        elif cached_only:
            return None
    
    while (
        num_hops <= max_hops
        and n_results <= min_results
        and time_elapsed < timeout
        ):

        if prevent_cylces:
            query = """
            MATCH (a:F2 {smiles: '%(smiles)s'})
            CALL apoc.path.expandConfig(a, {
            relationshipFilter: '<FRAG',
            minLevel: 0,
            maxLevel: %(num_hops)d,
            uniqueness: 'NODE_GLOBAL'
            }) YIELD path
            WITH DISTINCT last(nodes(path)) AS b
            MATCH (b)<-[e:FRAG]-(c:Mol)
            WHERE e.prop_synthon = '%(synthon)s'
            RETURN DISTINCT c.smiles AS smi, c.cmpd_ids AS ids
            """ % {
                "smiles": smiles,
                "synthon": synthon,
                "num_hops": num_hops
                }
        else:
            query = """
            MATCH (a:F2 {smiles: '%(smiles)s'})<-[:FRAG*0..%(num_hops)d]-(b:F2)<-[e:FRAG]-(c:Mol)
            WHERE e.prop_synthon='%(synthon)s'
            WITH c.smiles AS smi, c.cmpd_ids AS ids
            RETURN DISTINCT smi, ids
            """ % {
                "smiles": smiles,
                "synthon": synthon,
                "num_hops": num_hops
            }

        if limit is not None:
            query = query + f" LIMIT {limit}"

        try:
            records = run_query(query)
        except Exception as e:
            mrich.error(index, e)
            raise Exception(f"{smiles=} {synthon=} {num_hops=} {e}")

        results = []
        for record in records:
            if record:
                results.append((record["ids"], record["smi"]))
        
        time_elapsed = time.time() - t0
        n_results = len(results)
        num_hops += 1

    if cache_dir:
        json.dump(results, open(cache_file, "wt"), indent=2)

    logging.info(f"Success {index} {smiles} {synthon} #results: {len(results)} (#hops: {num_hops-1}, time: {time_elapsed:.2f}s)")

    return results


def get_impure_expansions(
    smiles: str,
    synthon: str,
    max_hops: int = CONFIG["KNITWORK_MAX_HOPS"],
    limit: int | None = CONFIG["KNITWORK_NLIMIT"],
    index: int | None = None,
    prevent_cylces: bool = CONFIG["KNITWORK_PREVENT_CYCLES"],
    min_results: int = CONFIG["KNITWORK_MIN_RESULTS"],
    timeout: float = CONFIG["KNITWORK_QUERY_TIMEOUT"],
    cache_dir=None,
    cached_only=False,
):

    num_hops = 0
    n_results = 0
    time_elapsed = 0.0
    t0 = time.time()

    logging.info(f"Starting impure expansion {index} {smiles} {synthon}")

    if cache_dir:
        cache_file = cache_dir / f"impure_{smiles}_{synthon}_{max_hops}.json"
        if cache_file.exists():
            logging.info(f"Using cache {index} {smiles} {synthon}")
            return json.load(open(cache_file, "rt"))
        elif cached_only:
            return None

    sig_factory = load_sig_factory(
        fdef_file=CONFIG["FINGERPRINT_FDEF"],
        max_point_count=CONFIG["FINGERPRINT_MAXPOINTCOUNT"],
        bins=json.loads(CONFIG["FINGERPRINT_BINS"]),
    )

    vector = calc_pharm_fp(MolFromSmiles(synthon), sig_factory, as_str=False)

    threshold = CONFIG["KNITWORK_SIMILARITY_THRESHOLD"]
    metric = CONFIG["KNITWORK_SIMILARITY_METRIC"]

    while (
        num_hops <= max_hops
        and n_results <= min_results
        and (timeout is None or time_elapsed < timeout)
    ):
        if prevent_cylces:
            query = """
            MATCH (a:F2 {smiles: '%(smiles)s'})
            CALL apoc.path.expandConfig(a, {
              relationshipFilter: '<FRAG',
              minLevel: 0,
              maxLevel: %(num_hops)d,
              uniqueness: 'NODE_GLOBAL'
            }) YIELD path
            WITH DISTINCT last(nodes(path)) AS b
            MATCH (b)<-[e:FRAG]-(c:Mol)
            WHERE e.prop_pharmfp IS NOT NULL
            WITH %(metric)s(e.prop_pharmfp, %(vector)s) AS sim, c.smiles AS smi, e.prop_synthon AS syn, c.cmpd_ids AS ids
            WHERE sim >= %(threshold)d
            AND NOT e.prop_synthon='%(synthon)s'
            RETURN DISTINCT smi, syn, sim, ids
            """ % {
                "smiles": smiles,
                "synthon": synthon,
                "num_hops": num_hops,
                "metric": metric,
                "vector": vector,
                "threshold": threshold
            }
        else:
            query = """
            MATCH (a:F2 {smiles: '%(smiles)s'})<-[:FRAG*0..%(num_hops)d]-(b:F2)<-[e:FRAG]-(c:Mol)
            WHERE e.prop_pharmfp IS NOT NULL
            WITH %(metric)s(e.prop_pharmfp, %(vector)s) AS sim, c.smiles AS smi, e.prop_synthon AS syn, c.cmpd_ids AS ids
            WHERE sim >= %(threshold)d
            AND NOT e.prop_synthon='%(synthon)s'
            RETURN DISTINCT smi, syn, sim, ids
            """ % {
                "smiles": smiles,
                "synthon": synthon,
                "num_hops": num_hops,
                "metric": metric,
                "vector": vector,
                "threshold": threshold
            }

        if limit is not None:
            query = query + f" LIMIT {limit}"

        try:
            records = run_query(query)
        except Exception as e:
            mrich.error(index, e)
            raise Exception(f"{smiles=} {synthon=} {num_hops=} {e}")

        results = []
        for record in records:
            if record:
                results.append(
                    (
                        record["smi"],  # expansion
                        record["syn"],  # synthon
                        record["sim"],  # similarity
                        record["ids"],  # compound names / IDs
                    )
                )

        time_elapsed = time.time() - t0
        n_results = len(results)
        num_hops += 1

    if cache_dir:
        json.dump(results, open(cache_file, "wt"), indent=2)

    logging.info(f"Success {index} {smiles} {synthon} #results: {len(results)} (#hops: {num_hops-1}, time: {time_elapsed:.2f}s)")

    return results


def get_enumeration(
    smiles: str,
    timeout: float | None = None
):
    """Get molecules connected to a fragment with the given SMILES."""

    query = """
            MATCH (a:F2 {smiles: '%(smiles)s'})<-[e:FRAG]-(c:Mol)
            WHERE NOT c.smiles='%(smiles)s'
            RETURN DISTINCT c.smiles AS smiles, e.prop_synthon AS synthon, c.cmp_ids AS cmp_ids
            """ % {
                "smiles": smiles,
            }

    records = run_query(query, timeout=timeout)
    return [
        (record["smiles"], record["synthon"], record["cmp_ids"])
        for record in records
        if record
    ]
