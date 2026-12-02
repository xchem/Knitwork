from pathlib import Path

import mrich
from joblib import Parallel, delayed
import pandas as pd
from rdkit.Chem import MolFromSmiles, MolToSmiles, PandasTools

from .config import CONFIG
from .query import close_driver, get_enumeration


def enumerate(
    mol_df: "pd.DataFrame",
    output_dir: str | Path = "knitwork_output",
    smiles_col: str = "smiles",
    mol_col: str = "ROMol",
    inspiration_col: str = "ID",
) -> "pd.DataFrame":
    """Enumerate database molecules connected to each input molecule."""

    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    mrich.var("output_dir", output_dir)

    input_rows = []
    original_isomeric_smiles = set()
    for index, row in mol_df.iterrows():
        mol = row.get(mol_col)
        if mol is None or not hasattr(mol, "GetAtoms"):
            mrich.warning(
                f"Input row {index!r} has no valid {mol_col}; trying {smiles_col}"
            )
            smiles = row.get(smiles_col)
            if not isinstance(smiles, str) or not smiles.strip():
                mrich.warning(
                    f"Skipping input row {index!r}: no valid SMILES in {smiles_col}"
                )
                continue
            mol = MolFromSmiles(smiles)
            if mol is None:
                mrich.warning(
                    f"Skipping input row {index!r}: could not parse {smiles_col}"
                )
                continue

        smiles = MolToSmiles(mol, isomericSmiles=True)
        inspiration = row.get(inspiration_col)
        if pd.isna(inspiration):
            inspiration = index

        input_rows.append((smiles, inspiration))
        original_isomeric_smiles.add(smiles)

    try:
        results = Parallel(
            n_jobs=CONFIG["KNITWORK_NUM_CONNECTIONS"],
            backend="threading",
        )(
            delayed(get_enumeration)(
                smiles,
                timeout=CONFIG["KNITWORK_QUERY_TIMEOUT"],
            )
            for smiles, _ in input_rows
        )
    finally:
        close_driver()

    data = []
    for (inspiration_smiles, inspiration), enumeration_results in zip(
        input_rows, results
    ):
        for smiles, synthon, cmpd_ids in enumeration_results:
            mol = MolFromSmiles(smiles)
            if mol is None:
                mrich.warning("Skipping invalid enumeration SMILES:", smiles)
                continue

            if MolToSmiles(mol, isomericSmiles=True) in original_isomeric_smiles:
                mrich.warning(
                    "Skipping enumeration SMILES that matches input molecule:", smiles
                )
                continue

            data.append(
                {
                    "smiles": smiles,
                    "ROMol": mol,
                    "inspiration": inspiration,
                    "inspiration_smiles": inspiration_smiles,
                    "synthon": synthon,
                    "catalogue_ids": cmpd_ids,
                }
            )

    df = pd.DataFrame(
        data,
        columns=[
            "smiles",
            "ROMol",
            "inspiration",
            "inspiration_smiles",
            "synthon",
            "catalogue_ids",
        ],
    )
    df.loc[:, "ID"] = df.index

    pickle_path = output_dir / "enumerations.pkl.gz"
    mrich.writing(pickle_path)
    df.to_pickle(pickle_path)

    sdf_path = output_dir / "enumeration.sdf"
    mrich.writing(sdf_path)
    PandasTools.WriteSDF(
        df,
        str(sdf_path),
        molColName="ROMol",
        idName="ID",
        properties=df.columns,
    )

    mrich.var("#enumerations", len(df))

    return df