###############################################################################
###############################################################################

# Program: 01_Prepare_ICANS_Data.py
# Author: Sergio Cámara Peña
# Version: FINAL
# Additional info: Requires the full V4 atlas H5AD. Run 02_Impute_ICANS.R
# next with the same project and output directories.
# Machine: Rocinante

###############################################################################
###############################################################################

# %% Command-line and environment path configuration
import argparse
import os
from pathlib import Path
import sys

script_dir = Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()
article_dir = next(
    (parent for parent in (script_dir, *script_dir.parents) if parent.name == "Article"),
    script_dir / "Article" if (script_dir / "Article").is_dir() else script_dir,
)
parser = argparse.ArgumentParser(
    description="Prepare patient-level input for the ICANS sensitivity analysis."
)
parser.add_argument(
    "--project-dir",
    type=Path,
    default=os.environ.get("CART_ATLAS_PROJECT_DIR") or str(article_dir),
    help="Project root (env: CART_ATLAS_PROJECT_DIR; default: Article directory).",
)
parser.add_argument(
    "--output-dir",
    type=Path,
    help="Output directory (default: PROJECT_DIR/Resultados_Figuras/Data/Supplementary_Note_2).",
)
if "__file__" in globals() and "ipykernel" not in sys.modules and not hasattr(sys, "ps1"):
    args = parser.parse_args()
else:
    args, _ = parser.parse_known_args()

project_dir = args.project_dir.expanduser().resolve()
if not project_dir.is_dir():
    parser.error(f"Project directory does not exist: {project_dir}")
output_dir = args.output_dir or project_dir / "Resultados_Figuras" / "Data" / "Supplementary_Note_2"
output_file = output_dir.expanduser().resolve() / "IAC_ICANS_data_for_multiple_imputation.csv"

atlas_name = "Python_scVI_adata_big_V4_state4.h5ad"
input_candidates = (
    project_dir / "Input" / atlas_name,
    project_dir / "Resultados" / "Joined_datasets" / "Raw_Atlas" / atlas_name,
)
input_file = next((path for path in input_candidates if path.is_file()), None)
if input_file is None:
    checked = ", ".join(str(path) for path in input_candidates)
    raise FileNotFoundError(f"Required atlas input file does not exist. Checked: {checked}")
if output_file.exists():
    raise FileExistsError(f"Output file already exists: {output_file}")

# %% Import libraries
import numpy as np
import pandas as pd
import scanpy as sc


# %% Define patient metadata
patient_id = "Norm_Patient_Name"
iac_label = "Monocyte-like T cells"
icans_categories = {"0", "1-2", "3-4"}

# Original name in AnnData: name used in the patient table
metadata_columns = {
    "ICANS_Grade_Range": "ICANS_Grade_Range",
    "orig_ident": "Study",
    "Age_Range": "Age_Range",
    "Sex": "Sex",
    "Person_source_General": "Disease_General",
    "Person_source_Specific": "Disease_Specific",
    "ScFv": "ScFv",
    "CAR_Construct": "CAR_Construct",
    "CRS_Grade_Range": "CRS_Grade_Range",
}

needed_columns = [
    patient_id,
    "Time_Point_Ranges",
    "STATUS",
    "manual_celltype_annotation_high",
    *metadata_columns,
]


def first_nonmissing(values):
    """Return the unique observed patient value, or NA."""
    values = values.dropna()
    return values.iloc[0] if len(values) else np.nan


def check_patient_variable(data, column):
    """Check that a patient does not have conflicting metadata."""
    n_values = data.groupby(patient_id, observed=True)[column].nunique(dropna=True)
    patients = n_values[n_values > 1].index.tolist()
    if patients:
        raise ValueError(f"Patients with conflicting values for {column}: {patients}")


def simplify_costim(value):
    """Extract CD28 or 4-1BB from the CAR construct."""
    if pd.isna(value):
        return np.nan

    groups = [group for group in ["CD28", "4-1BB"] if group in str(value)]
    if len(groups) > 1:
        raise ValueError(f"CAR construct has two costimulatory domains: {value}")
    return groups[0] if groups else np.nan


# %% Read infusion product metadata for patients with disease
# Backed mode avoids loading the expression matrix.
adata = sc.read_h5ad(input_file, backed="r")
try:
    missing_columns = sorted(set(needed_columns) - set(adata.obs.columns))
    if missing_columns:
        raise KeyError(f"Missing AnnData columns: {missing_columns}")

    cell_filter = (
        (adata.obs["Time_Point_Ranges"] == "Infusion_Product")
        & (adata.obs["STATUS"] == "DISEASE")
    )
    obs = adata.obs.loc[cell_filter, needed_columns].copy()
finally:
    adata.file.close()

if obs.empty or obs[patient_id].isna().any():
    raise ValueError("The filtered data are empty or contain missing patient IDs.")

print("Filtered cells:", len(obs))
print("Patients:", obs[patient_id].nunique())


# %% Validate and aggregate patient metadata
for column in metadata_columns:
    check_patient_variable(obs, column)

observed_icans = set(obs["ICANS_Grade_Range"].dropna().astype(str))
unexpected_icans = observed_icans - icans_categories
if unexpected_icans:
    raise ValueError(f"Unexpected ICANS categories: {sorted(unexpected_icans)}")

obs["IAC_cell"] = obs["manual_celltype_annotation_high"] == iac_label
patient_aggregation = {
    new_name: (old_name, first_nonmissing)
    for old_name, new_name in metadata_columns.items()
}
patient_aggregation["IAC_presence"] = (
    "IAC_cell",
    lambda values: "Yes" if values.any() else "No",
)

patient_info = (
    obs.groupby(patient_id, observed=True, sort=True)
    .agg(**patient_aggregation)
    .reset_index()
)
if len(patient_info) != obs[patient_id].nunique():
    raise ValueError("The patient-level table has an unexpected number of rows.")
if patient_info[patient_id].duplicated().any():
    raise ValueError("The patient-level table contains duplicate patients.")


# %% Derive age groups and costimulatory domains
patient_info["CoStim"] = patient_info["CAR_Construct"].apply(simplify_costim)

# Combine the two age groups below 40 years to reduce sparse categories.
age_mapping = {
    "<20": "<40",
    "20-40": "<40",
    "40-60": "40-60",
    ">60": ">60",
}
unexpected_age = set(patient_info["Age_Range"].dropna()) - set(age_mapping)
if unexpected_age:
    raise ValueError(f"Unexpected age categories: {sorted(unexpected_age)}")

patient_info["Age_Group"] = patient_info["Age_Range"].map(age_mapping)
patient_info["ICANS_missing"] = patient_info["ICANS_Grade_Range"].isna()
patient_info["CRS_missing"] = patient_info["CRS_Grade_Range"].isna()


# %% Report outcome availability
print("\nICANS categories:")
print(patient_info["ICANS_Grade_Range"].value_counts(dropna=False))

for group in ["IAC_presence", "Study"]:
    print(f"\nICANS missingness by {group}:")
    print(pd.crosstab(patient_info[group], patient_info["ICANS_missing"], margins=True))

# CRS is excluded from imputation because it is missing in the same patients.
print("\nICANS and CRS missingness overlap:")
print(pd.crosstab(patient_info["ICANS_missing"], patient_info["CRS_missing"], margins=True))


# %% Save the imputation input
imputation_columns = [
    patient_id,
    "ICANS_Grade_Range",
    "IAC_presence",
    "Study",
    "Age_Group",
    "Sex",
    "CoStim",
]
output_file.parent.mkdir(parents=True, exist_ok=True)
patient_info[imputation_columns].to_csv(output_file, index=False, mode="x")
print("\nPatient-level imputation input:", output_file)

# %% End of script
