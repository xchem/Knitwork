import mrich
from mrich import print

import time
import asyncio
import pandas as pd
from json import loads
from pathlib import Path
from rich.progress import Progress
from joblib import Parallel, delayed
from rdkit.Chem import MolFromSmiles, PandasTools

from .config import CONFIG, print_config
from .query import get_pure_expansions, get_impure_expansions, close_driver


def pure_merge(
    pairs_df: "pd.DataFrame",
    output_dir: str = "knitwork_output",
    cached_only: bool = False,
    limit: int = CONFIG["KNITWORK_NLIMIT"],
    timeout: float = CONFIG["KNITWORK_QUERY_TIMEOUT"],
) -> "pd.DataFrame":
    """Generate 'pure' Knitwork merges'"""

    mrich.h2("knitwork.knit.pure_merge()")
    print_config("GRAPH_LOCATION")
    print_config("KNITWORK")

    output_dir, cache_dir = create_dirs(output_dir)

    substructure_pairs = get_unique_substructure_pairs(pairs_df)

    # custom logger
    import logging, sys

    logging.basicConfig(stream=sys.stdout, level=logging.INFO, force=True)

    # parallel merging
    results = Parallel(
        n_jobs=CONFIG["KNITWORK_NUM_CONNECTIONS"],
        backend="threading",
    )(
        delayed(get_pure_expansions)(
            smiles,
            synthon,
            index=i,
            cache_dir=cache_dir,
            cached_only=cached_only,
            limit=limit,
            timeout=timeout,
        )
        for i, (_, smiles, synthon) in enumerate(substructure_pairs)
    )

    # close graph connection
    close_driver()

    if not results:
        mrich.error("No results")
        return None

    # process results
    data = []
    for ((hit1, hit2), subnode, synthon), result in zip(substructure_pairs, results):

        if result is None:
            mrich.warning("Skipping", hit1, hit2, subnode, synthon)
            continue

        for names, merge in result:
            data.append(
                dict(
                    ID_A=hit1,
                    ID_B=hit2,
                    subnode_A=subnode,
                    synthon_B=synthon,
                    merge_smiles=merge,
                    catalogue_names=names,
                )
            )

    mrich.var("#merges", len(data))

    df = pd.DataFrame(data)
    df.loc[:, "ROMol"] = df["merge_smiles"].apply(MolFromSmiles)

    # write pickle
    df_path = output_dir / "pure_merges.pkl.gz"
    mrich.writing(df_path)
    df.to_pickle(df_path)

    df.loc[:, "ID"] = df.index

    # write SDF
    sdf_path = output_dir / "pure_merges.sdf"
    mrich.writing(sdf_path)
    PandasTools.WriteSDF(
        df,
        str(sdf_path),
        molColName="ROMol",
        idName="ID",
        properties=df.columns,
    )

    return df


def impure_merge(
    pairs_df: "pd.DataFrame",
    output_dir: str = "knitwork_output",
    cached_only: bool = False,
    limit: int = CONFIG["KNITWORK_NLIMIT"],
    timeout: float = CONFIG["KNITWORK_QUERY_TIMEOUT"],
) -> "pd.DataFrame":
    """Generate 'impure' Knitwork merges'"""

    mrich.h2("knitwork.knit.impure_merge()")
    print_config("GRAPH_LOCATION")
    print_config("KNITWORK")
    print_config("FINGERPRINT")

    output_dir, cache_dir = create_dirs(output_dir)

    substructure_pairs = get_unique_substructure_pairs(pairs_df)

    # custom logger
    import logging, sys

    logging.basicConfig(stream=sys.stdout, level=logging.INFO, force=True)

    # parallel merging
    results = Parallel(
        n_jobs=CONFIG["KNITWORK_NUM_CONNECTIONS"],
        backend="threading",
    )(
        delayed(get_impure_expansions)(
            smiles,
            synthon,
            index=i,
            cache_dir=cache_dir,
            cached_only=cached_only,
            limit=limit,
            timeout=timeout,
        )
        for i, (_, smiles, synthon) in enumerate(substructure_pairs)
    )

    # close graph connection
    close_driver()

    if not results:
        mrich.error("No results")
        return None

    # process results
    data = []
    for ((hit1, hit2), subnode, synthon), result in zip(substructure_pairs, results):

        if result is None:
            mrich.warning("Skipping", hit1, hit2, subnode, synthon)
            continue

        for expansion, result_synthon, similarity, ids in result:
            data.append(
                dict(
                    ID_A=hit1,
                    ID_B=hit2,
                    subnode_A=subnode,
                    synthon_B=synthon,
                    merge_smiles=expansion,
                    catalogue_names=ids,
                    similarity=similarity,
                    result_synthon=result_synthon,
                )
            )

    mrich.var("#merges", len(data))

    df = pd.DataFrame(data)
    df.loc[:, "ROMol"] = df["merge_smiles"].apply(MolFromSmiles)

    # write pickle
    df_path = output_dir / "impure_merges.pkl.gz"
    mrich.writing(df_path)
    df.to_pickle(df_path)

    df.loc[:, "ID"] = df.index

    # write SDF
    sdf_path = output_dir / "impure_merges.sdf"
    mrich.writing(sdf_path)
    PandasTools.WriteSDF(
        df,
        str(sdf_path),
        molColName="ROMol",
        idName="ID",
        properties=df.columns,
    )

    return df


def create_dirs(output_dir: str | Path) -> (Path, Path):
    """Create output and cache directories"""

    output_dir = Path(output_dir)
    if not output_dir.exists():
        mrich.writing(output_dir)
        output_dir.mkdir(parents=True)

    cache_dir = output_dir / "cache"
    mrich.var("cache_dir", cache_dir)
    if not cache_dir.exists():
        mrich.writing(cache_dir)
        cache_dir.mkdir(parents=True)

    return output_dir, cache_dir


def get_unique_substructure_pairs(df):
    substructure_pairs = set()
    SEEN_PAIRS_CACHE = set()

    for i, row in df.iterrows():
        for subnode_A in row["subnodes_A"]:
            for synthon_B in row["synthons_B"]:
                substructure_pair = (subnode_A, synthon_B)

                if substructure_pair in SEEN_PAIRS_CACHE:
                    continue

                SEEN_PAIRS_CACHE.add(substructure_pair)
                substructure_pairs.add((i, subnode_A, synthon_B))

    SEEN_PAIRS_CACHE.clear()

    mrich.var("#unique substructure pairs", len(substructure_pairs))
    return substructure_pairs
