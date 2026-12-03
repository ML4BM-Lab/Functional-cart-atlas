###############################################################################
###############################################################################

# Program: Supplementary_Table_10.py
# Author: Sergio Cámara Peña
# Date: 30/07/2025
# Version: FINAL
# Additional info: Run Supplementary_Table_10_Exact_CI.R next to use the temporary study counts.
# Machine: Rocinante

###############################################################################
###############################################################################

# %% Command-line and environment path configuration

import argparse
import os
from hashlib import sha256
from pathlib import Path

_SCRIPT_DIR = Path(__file__).resolve().parent if "__file__" in globals() else Path.cwd()
_ARTICLE_DIR = next(
    (candidate for candidate in (_SCRIPT_DIR, *_SCRIPT_DIR.parents) if candidate.name == "Article"),
    _SCRIPT_DIR / "Article" if (_SCRIPT_DIR / "Article").is_dir() else _SCRIPT_DIR,
)
_path_parser = argparse.ArgumentParser()
_path_parser.add_argument(
    "--project-dir",
    default=os.environ.get("CART_ATLAS_PROJECT_DIR", str(_ARTICLE_DIR)),
    help="Root containing the repository-relative data, results, figure, model, and metadata subdirectories.",
)
_path_parser.add_argument(
    "--study-counts-out",
    type=Path,
    help="Override the default path for temporary study counts outside the repository.",
)
_path_args, _unknown_path_args = _path_parser.parse_known_args()
project_dir = Path(_path_args.project_dir).expanduser().resolve()
if not project_dir.is_dir():
    raise FileNotFoundError(
        f"Project directory does not exist: {project_dir}. "
        "Set --project-dir or CART_ATLAS_PROJECT_DIR."
    )

repository_dir = _ARTICLE_DIR.parent
study_counts_path = _path_args.study_counts_out
if study_counts_path is None:
    if project_dir == repository_dir or repository_dir in project_dir.parents:
        project_key = sha256(str(project_dir).encode("utf-8")).hexdigest()
        study_counts_path = repository_dir.parent / f".Supplementary_Table_10_Study_Counts-{project_key}.csv"
    else:
        study_counts_path = project_dir / ".Supplementary_Table_10_Study_Counts.csv"
study_counts_path = study_counts_path.expanduser().resolve()
if study_counts_path == repository_dir or repository_dir in study_counts_path.parents:
    raise ValueError("Temporary study counts must be outside the repository.")
if study_counts_path.exists():
    raise FileExistsError(
        f"Temporary study counts already exist: {study_counts_path}. "
        "Complete or diagnose the previous run of Supplementary_Table_10_Exact_CI.R first."
    )
if not study_counts_path.parent.is_dir():
    raise FileNotFoundError(f"Study counts directory does not exist: {study_counts_path.parent}")

def _require_path(path):
    if not path.exists():
        raise FileNotFoundError(f"Required input path does not exist: {path}")
    return path


def _input_path(directory, filename):
    path = directory / filename
    if path.exists():
        return path
    atlas_filenames = {
        "Python_scVI_adata_big_V4_state4.h5ad",
        "Python_scVI_adata_big_V4_state4_Normalized.h5ad",
        "Atlas_integ_scArches_FINAL_V5.h5ad",
    }
    atlas_directories = (
        project_dir / "Input",
        project_dir / "Resultados" / "Joined_datasets" / "Raw_Atlas",
    )
    if filename in atlas_filenames and directory in atlas_directories:
        alternate_paths = [
            candidate / filename for candidate in atlas_directories if candidate != directory
        ]
        for alternate_path in alternate_paths:
            if alternate_path.exists():
                return alternate_path
        checked_paths = [path, *alternate_paths]
        raise FileNotFoundError(
            "Required atlas input file does not exist. Checked: "
            + ", ".join(str(candidate) for candidate in checked_paths)
        )
    raise FileNotFoundError(f"Required input path does not exist: {path}")


def _output_path(directory, filename):
    directory.mkdir(parents=True, exist_ok=True)
    return directory / filename


# %% Load libraries
import h5py
import pandas as pd
from anndata.experimental import read_elem
from scipy.stats import fisher_exact

PATIENT = "Norm_Patient_Name"
STUDY = "orig_ident"
GRADE_RANGE = "ICANS_Grade_Range"
CELL_TYPE = "manual_celltype_annotation_high"
INCLUDED_GRADES = ["1-2", "3-4"]
GRADE_STAGES = {
    "0": "Excluded_IP_ICANS_Grade_0",
    "1-2": "Included_ICANS_1_2",
    "3-4": "Included_ICANS_3_4",
}
COUNT_COLUMNS = [
    "IAC_Yes_ICANS_3_4", "IAC_Yes_ICANS_1_2",
    "IAC_No_ICANS_3_4", "IAC_No_ICANS_1_2",
]
METADATA_COLUMNS = [
    PATIENT, STUDY, "STATUS", "Person_source_General", "Time_Point_Ranges",
    "Time_Point", "ICANS", "ICANS_Grade", GRADE_RANGE,
]

# %% Read only the required fields in obs
input_path = _input_path(project_dir / "Input", "Python_scVI_adata_big_V4_state4.h5ad")
with h5py.File(input_path, "r") as atlas:
    obs = pd.DataFrame({
        column: read_elem(atlas["obs"][column])
        for column in [*METADATA_COLUMNS, CELL_TYPE]
    })
obs[GRADE_RANGE] = obs[GRADE_RANGE].astype(object).replace(0, "0")

# %% Validate atlas metadata before reducing it to one row per patient
metadata = obs[METADATA_COLUMNS].drop_duplicates()
for column in (PATIENT, STUDY):
    labels = metadata[column].astype("string")
    if labels.isna().any() or labels.eq("").any() or labels.ne(labels.str.strip()).any():
        raise ValueError(f"Missing, blank or untrimmed values in {column}.")
if metadata[PATIENT].drop_duplicates().str.casefold().duplicated().any():
    raise ValueError("Patient identifiers differ only in case.")
if not metadata["STATUS"].isin(["DISEASE", "HEALTHY"]).all():
    raise ValueError("Missing or unexpected patient status.")
if metadata["STATUS"].eq("HEALTHY").ne(metadata["Person_source_General"].eq("Healthy donor")).any():
    raise ValueError("Patient status disagrees with the healthy donor label.")

detail_ip = metadata["Time_Point"].isin(["Patient_Infusion_Product", "Healthy_Infusion_Product"])
range_ip = metadata["Time_Point_Ranges"].eq("Infusion_Product")
if metadata["Time_Point_Ranges"].isna().any() or range_ip.ne(detail_ip).any():
    raise ValueError("Missing or inconsistent infusion product time-point metadata.")
if (range_ip & metadata["Time_Point"].eq("Patient_Infusion_Product").ne(metadata["STATUS"].eq("DISEASE"))).any():
    raise ValueError("Infusion product designation disagrees with patient status.")

validated_columns = [STUDY, "STATUS", GRADE_RANGE, "ICANS_Grade", "ICANS"]
conflicts = metadata.groupby(PATIENT, observed=True)[validated_columns].nunique().gt(1)
for column in conflicts:
    conflicting_ids = conflicts.index[conflicts[column]]
    if len(conflicting_ids):
        examples = ", ".join(conflicting_ids[:5])
        raise ValueError(f"{len(conflicting_ids)} patients with conflicting {column} values: {examples}")

grade_range = metadata[GRADE_RANGE]
raw_grade = metadata["ICANS_Grade"]
expected_range = raw_grade.map({0: "0", 1: "1-2", 2: "1-2", 3: "3-4", 4: "3-4"})
if (grade_range.notna() & ~grade_range.isin(GRADE_STAGES)).any() or (
    raw_grade.notna() & expected_range.isna()
).any():
    raise ValueError("Unexpected ICANS grade or grade range.")
if (grade_range.notna() & expected_range.notna() & grade_range.ne(expected_range)).any():
    raise ValueError("ICANS grade disagrees with the recorded grade range.")
icans_flag = metadata["ICANS"]
if (icans_flag.notna() & ~icans_flag.isin(["YES", "NO"])).any() or (
    (icans_flag.eq("YES") & grade_range.eq("0"))
    | (icans_flag.eq("NO") & grade_range.isin(INCLUDED_GRADES))
).any():
    raise ValueError("ICANS indicator disagrees with the recorded grade range or has an invalid value.")

# %% Build the common patient cohort
patients = metadata[[PATIENT, STUDY, "STATUS"]].drop_duplicates().set_index(
    PATIENT, verify_integrity=True
)
ip_cells = obs.loc[
    obs["Time_Point_Ranges"].eq("Infusion_Product") & obs["STATUS"].eq("DISEASE"),
    [PATIENT, GRADE_RANGE, CELL_TYPE],
].copy()
ip_cells["IAC_cell"] = ip_cells[CELL_TYPE].eq("Monocyte-like T cells")
ip_patients = ip_cells.groupby(PATIENT, observed=True).agg(
    IAC_positive=("IAC_cell", "any"),
    ICANS_Grade_Range=(GRADE_RANGE, "first"),
)
ip_patients["IACs"] = ip_patients["IAC_positive"].map({True: "Yes", False: "No"})
analysis_data = ip_patients.loc[ip_patients[GRADE_RANGE].isin(INCLUDED_GRADES)].join(
    patients[STUDY], validate="one_to_one"
)


def _contingency(data):
    return pd.crosstab(data[GRADE_RANGE], data["IACs"]).reindex(
        index=INCLUDED_GRADES, columns=["No", "Yes"], fill_value=0
    )


def _fisher_counts(contingency):
    # Rows are IAC Yes/No, columns are severe/mild ICANS.
    return contingency.loc[["3-4", "1-2"], ["Yes", "No"]].to_numpy().T


contingency_table = _contingency(analysis_data)
table_2x2 = _fisher_counts(contingency_table)
if (table_2x2.sum(axis=0) == 0).any() or (table_2x2.sum(axis=1) == 0).any():
    raise ValueError("Global Fisher table row and column totals must be positive.")
oddsratio, p_value = fisher_exact(table_2x2, alternative="two-sided")

# %% Build the participant selection table and study counts
flow = patients[[STUDY]].copy()
flow["Selection"] = "Excluded_Healthy_Donors"
flow.loc[patients["STATUS"].eq("DISEASE"), "Selection"] = "Excluded_No_IP"
ip_stages = ip_patients[GRADE_RANGE].map(GRADE_STAGES).fillna("Excluded_IP_Unusable_ICANS")
flow.loc[ip_patients.index, "Selection"] = ip_stages
stage_columns = [
    "Excluded_Healthy_Donors", "Excluded_No_IP", "Excluded_IP_Unusable_ICANS",
    *GRADE_STAGES.values(),
]
selection = pd.crosstab(flow[STUDY], flow["Selection"]).reindex(
    columns=stage_columns, fill_value=0
)
initial_participants = patients.groupby(STUDY, observed=True).size()
selection.insert(0, "Initial_Participants", initial_participants)
included_columns = [GRADE_STAGES[grade] for grade in INCLUDED_GRADES]
selection["Included_Total"] = selection[included_columns].sum(axis=1)
if not selection["Initial_Participants"].eq(selection[stage_columns].sum(axis=1)).all():
    raise ValueError("Patient selection stages do not reconcile with the initial participants.")
included_ids = flow.index[flow["Selection"].isin(included_columns)]
if set(included_ids) != set(analysis_data.index):
    raise ValueError("The selection and Fisher cohorts contain different patients.")
if "Total" in selection.index:
    raise ValueError("Study identifier Total conflicts with the selection total.")
selection.loc["Total"] = selection.sum(axis=0)

study_counts = pd.DataFrame.from_dict(
    {
        study: _fisher_counts(_contingency(data)).ravel()
        for study, data in analysis_data.groupby(STUDY, observed=True, sort=True)
    },
    orient="index",
    columns=COUNT_COLUMNS,
)
if not (study_counts.sum(axis=0).to_numpy() == table_2x2.ravel()).all():
    raise ValueError("Study counts do not reconcile with the global Fisher table.")

# %% Save supplementary table data
output_dir = project_dir / "Resultados_Figuras" / "Data"
contingency_table.to_csv(
    _output_path(output_dir, "Supplementary_Table_10_Contingency.csv"),
    index_label="ICANS_Grade_Range",
)
pd.DataFrame(
    table_2x2,
    index=["IAC Yes", "IAC No"],
    columns=["Severe ICANS", "Mild ICANS"],
).to_csv(_output_path(output_dir, "Supplementary_Table_10_Fisher_2x2.csv"), index_label="IACs")
pd.DataFrame([{
    "Odds_Ratio": oddsratio,
    "P_Value": p_value,
}]).to_csv(_output_path(output_dir, "Supplementary_Table_10_Fisher.csv"), index=False)

selection.to_csv(
    _output_path(output_dir, "Supplementary_Table_10_Patient_Selection.csv"),
    index_label="Study_ID",
)
study_counts.to_csv(study_counts_path, index_label="Study_ID", mode="x")

# %% End of script
