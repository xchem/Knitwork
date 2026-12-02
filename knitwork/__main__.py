import mrich
from typer import Typer
from pathlib import Path
import json

app = Typer()


@app.command()
def fragment(
    input_sdf: str,
    output_dir: str = "fragment_output",
    config_path: str = None,
    timeout: float | None = None,
):
    """Fragment and pair up input molecules so that substructure matching can be run"""

    mrich.h1("FRAGMENT")

    init_config(config_path=config_path)

    from .fragment import fragment as frag
    from rdkit.Chem import PandasTools

    input_sdf = Path(input_sdf)
    mrich.var("input_sdf", input_sdf)
    mol_df = PandasTools.LoadSDF(str(input_sdf.resolve()))

    frag(mol_df, output_dir, timeout=timeout)


@app.command()
def pure_merge(
    fragment_dir: str = "fragment_output",
    output_dir: str = "knitwork_output",
    cached_only: bool = False,
    limit: int | None = None,
    timeout: float | None = None,
    config_path: str = None,
):
    """Enumerate 'pure' knitwork merges for each subnode-synthon pair"""

    mrich.h1("PURE MERGE")

    init_config(config_path=config_path)

    from .config import CONFIG
    from .knit import pure_merge as merge
    import pandas as pd

    fragment_dir = Path(fragment_dir)
    mrich.var("fragment_dir", fragment_dir)
    mrich.var("output_dir", output_dir)
    assert fragment_dir.exists()
    assert fragment_dir.is_dir()

    pairs_df = fragment_dir / "pairs.pkl.gz"
    mrich.var("pairs_df", pairs_df)
    pairs_df = pd.read_pickle(pairs_df)

    merge(
        pairs_df=pairs_df,
        output_dir=output_dir,
        cached_only=cached_only,
        limit=CONFIG["KNITWORK_NLIMIT"] if limit is None else limit,
        timeout=CONFIG["KNITWORK_QUERY_TIMEOUT"] if timeout is None else timeout,
    )


@app.command()
def impure_merge(
    fragment_dir: str = "fragment_output",
    output_dir: str = "knitwork_output",
    cached_only: bool = False,
    limit: int | None = None,
    timeout: float | None = None,
    config_path: str = None,
):
    """Enumerate 'impure' knitwork merges for each subnode-synthon pair"""

    mrich.h1("IMPURE MERGE")

    init_config(config_path=config_path)

    from .config import CONFIG
    from .knit import impure_merge as merge
    import pandas as pd

    fragment_dir = Path(fragment_dir)
    mrich.var("fragment_dir", fragment_dir)
    mrich.var("output_dir", output_dir)
    assert fragment_dir.exists()
    assert fragment_dir.is_dir()

    pairs_df = fragment_dir / "pairs.pkl.gz"
    mrich.var("pairs_df", pairs_df)
    pairs_df = pd.read_pickle(pairs_df)

    merge(
        pairs_df=pairs_df,
        output_dir=output_dir,
        cached_only=cached_only,
        limit=CONFIG["KNITWORK_NLIMIT"] if limit is None else limit,
        timeout=CONFIG["KNITWORK_QUERY_TIMEOUT"] if timeout is None else timeout,
    )


@app.command()
def enumerate(
    input_sdf: str,
    output_dir: str = "knitwork_output",
    config_path: str = None,
):
    """Enumerate all possible molecules from an input SDF file"""

    mrich.h1("ENUMERATE")
    
    init_config(config_path=config_path)

    from .enumerate import enumerate as enum
    from rdkit.Chem import PandasTools

    input_sdf = Path(input_sdf)
    mrich.var("input_sdf", input_sdf)
    mol_df = PandasTools.LoadSDF(str(input_sdf.resolve()))

    enum(mol_df, output_dir)


@app.command()
def configure(
    var: str,
    value: str,
    config_path: str = None,
    silent: bool = False,
):
    """Set a configuration variable"""

    init_config(config_path=config_path)

    from .config import VARIABLES, CONFIG, dump_config

    if var not in VARIABLES:
        mrich.error("Variable is not configurable:", var)
        mrich.var("accepted variables", VARIABLES, separator=":")
        raise ValueError(f"'{var}' is not configurable")

    t = VARIABLES[var]

    if t == bool:
        if value == "False":
            value = False
        elif value == "True":
            value = True
        else:
            raise ValueError(f"Value for {var} must be 'True' or 'False'")
    elif t == int | None:
        if value.lower() in {"none", "null"}:
            value = None
        else:
            value = int(value)
    elif t != str:
        value = t(value)

    if not silent:
        mrich.var(var, value)

    CONFIG[var] = value
    dump_config(CONFIG, config_path=config_path)


@app.command()
def combine_inputs(
    inputs: list[str],
    output: str,
    root: str = None,
):
    """Combine SDF inputs into a single file"""

    mrich.var("#inputs", len(inputs))
    mrich.var("inputs", inputs)
    mrich.var("output", output)
    mrich.var("root", root)

    from rdkit import Chem

    mols = []
    for sdf_file in inputs:

        if root:
            sdf_file = Path(root) / sdf_file

        suppl = Chem.SDMolSupplier(sdf_file)
        mols.extend([m for m in suppl if m is not None])

    mrich.writing(output)
    writer = Chem.SDWriter(output)
    for mol in mols:
        writer.write(mol)
    writer.close()


def init_config(
    config_path: str | Path | None = None,
) -> None:
    from .config import setup_config

    setup_config(config_path=config_path)


if __name__ == "__main__":
    app()
