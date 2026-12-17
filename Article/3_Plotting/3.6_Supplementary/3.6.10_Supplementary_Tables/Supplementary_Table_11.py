###############################################################################
###############################################################################

# Program: Supplementary_Table_11.py
# Date: 10/12/2026
# Version: FINAL
# Machine: Margaret

###############################################################################
###############################################################################

# %% Command-line and environment path configuration

import argparse
import os
from pathlib import Path
import sys

_SCRIPT_DIR = Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()
_ARTICLE_DIR = next(
    (candidate for candidate in (_SCRIPT_DIR, *_SCRIPT_DIR.parents) if candidate.name == "Article"),
    _SCRIPT_DIR / "Article" if (_SCRIPT_DIR / "Article").is_dir() else _SCRIPT_DIR,
)
_ATLAS_FILENAME = "Python_scVI_adata_big_V4_state4.h5ad"


# %% Load libraries

import h5py
import pandas as pd
from anndata.experimental import read_elem
from openpyxl.styles import Font, PatternFill
from openpyxl.utils import get_column_letter


# %% Prepare the supplementary table

OBS_COLUMNS = (
    "Antigen",
    "manual_celltype_annotation_high",
    "orig_ident",
    "Time_Point_Ranges",
    "Norm_Patient_Name",
    "Product_norm",
)
STUDY_NAMES = {
    "Bai_et_al": "Bai et al.",
    "Boroughs_et_al": "Boroughs et al.",
    "Deng_et_al": "Deng et al.",
    "Good_et_al": "Good et al.",
    "Haradvala_et_al": "Haradhvala et al.",
    "Li_X_Cancer_Cell_letter_et_al": "Li et al. (Cancer Cell letter)",
    "Li_X_et_al": "Li et al.",
    "Lynn_et_al": "Lynn et al.",
    "Melenhorst_et_al": "Melenhorst et al.",
    "Rodriguez_Marquez_et_al": "Rodriguez-Marquez et al.",
    "Sheih_et_al": "Sheih et al.",
    "Wang_et_al": "Wang et al.",
    "Xhangolli_et_al": "Xhangolli et al.",
}
TIME_POINT_STAGES = {
    "Infusion_Product": "IP",
    "<2_weeks": "Post-infusion",
    "2_weeks-3_months": "Post-infusion",
    ">3_months": "Post-infusion",
}
COUNTS = {
    "Patients with IACs": ("Norm_Patient_Name", "nunique"),
    "Samples with IACs": ("Product_norm", "nunique"),
    "IACs": ("Antigen", "size"),
}


def read_obs(h5ad_path):
    with h5py.File(h5ad_path, "r") as atlas:
        obs = atlas["obs"]
        return pd.DataFrame({column: read_elem(obs[column]) for column in OBS_COLUMNS})


def count_iacs(obs):
    iacs = obs.loc[
        obs["Antigen"].eq("Blood")
        & obs["manual_celltype_annotation_high"].eq("Monocyte-like T cells")
        & obs["Time_Point_Ranges"].isin(TIME_POINT_STAGES)
    ].copy()
    iacs["orig_ident"] = iacs["orig_ident"].astype(object)

    # Assign sampling stages before counting unique patients and samples.
    iacs["Sampling stage"] = iacs["Time_Point_Ranges"].map(TIME_POINT_STAGES)
    by_study = iacs.groupby(["orig_ident", "Sampling stage"], observed=True).agg(**COUNTS)
    studies = by_study.index.get_level_values("orig_ident").unique()
    study_stages = pd.MultiIndex.from_product(
        [studies, ("IP", "Post-infusion")], names=by_study.index.names
    )
    table = by_study.reindex(study_stages, fill_value=0).reset_index()
    table = table.rename(columns={"orig_ident": "Study"})
    table["Study"] = table["Study"].replace(STUDY_NAMES)
    return table


# %% Export the workbook

def write_xlsx(table, target):
    target.parent.mkdir(parents=True, exist_ok=True)
    with pd.ExcelWriter(target, engine="openpyxl") as writer:
        sheet_name = "IAC counts"
        table.to_excel(writer, sheet_name=sheet_name, index=False)
        sheet = writer.sheets[sheet_name]
        sheet.freeze_panes = "A2"
        sheet.auto_filter.ref = sheet.dimensions
        for index, column in enumerate(table.columns, start=1):
            header = sheet.cell(1, index)
            header.font = Font(bold=True)
            header.fill = PatternFill(fill_type="solid", fgColor="FFE8EEF4")
            text_width = max((len(value) for value in table[column] if isinstance(value, str)), default=0)
            sheet.column_dimensions[get_column_letter(index)].width = 3 + max(len(column), text_width)


# %% Command-line entry point

def main():
    parser = argparse.ArgumentParser(description="Export IAC counts for Extended Data Fig. 7c.")
    parser.add_argument(
        "--project-dir",
        type=Path,
        default=os.environ.get("CART_ATLAS_PROJECT_DIR", str(_ARTICLE_DIR)),
        help="Project root for the supplementary workbook (env: CART_ATLAS_PROJECT_DIR).",
    )
    parser.add_argument(
        "--h5ad", type=Path, default=os.environ.get("CART_ATLAS_H5AD"),
        help="Input atlas H5AD (env: CART_ATLAS_H5AD; default: Input, then Resultados/Joined_datasets/Raw_Atlas).",
    )
    if "__file__" in globals() and "ipykernel" not in sys.modules and not hasattr(sys, "ps1"):
        args = parser.parse_args()
    else:
        args, _ = parser.parse_known_args()
    project_dir = args.project_dir.expanduser().resolve()
    if not project_dir.is_dir():
        raise FileNotFoundError(
            f"Project directory does not exist: {project_dir}. "
            "Set --project-dir or CART_ATLAS_PROJECT_DIR."
        )

    data_dir = project_dir / "Resultados_Figuras" / "Data"
    candidates = (
        (args.h5ad.expanduser(),) if args.h5ad else (
            project_dir / "Input" / _ATLAS_FILENAME,
            project_dir / "Resultados" / "Joined_datasets" / "Raw_Atlas" / _ATLAS_FILENAME,
        )
    )
    h5ad_path = next((path for path in candidates if path.is_file()), None)
    if h5ad_path is None:
        raise FileNotFoundError("Required atlas file does not exist. Checked: " + ", ".join(map(str, candidates)))
    target = data_dir / "Supplementary_Table_11.xlsx"
    write_xlsx(count_iacs(read_obs(h5ad_path)), target)
    print(target)


if __name__ == "__main__":
    try:
        main()
    except (OSError, KeyError, ValueError) as error:
        raise SystemExit(f"Error: {error}") from None

# %% End of script
