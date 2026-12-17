###############################################################################
###############################################################################

# Program: Supplementary_Table_08.py
# Date: 10/12/2026
# Version: FINAL
# Additional info: Run IP_Composition_Patient_Analysis.py first with the same --project-dir.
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

# %% Load libraries
from numbers import Real

import pandas as pd
from openpyxl.styles import Font, PatternFill
from openpyxl.utils import get_column_letter

# %% Prepare the supplementary table sheets
STUDIES = {
    "Deng_et_al": "Deng et al.",
    "Haradvala_et_al": "Haradhvala et al.",
    "Li_X_et_al": "Li X. et al.",
    "Li_X_Cancer_Cell_letter_et_al": "Li X. et al. (Cancer Cell letter)",
}
SEX = {"F": "Women", "M": "Men"}
ED4E_TYPES = {
    "Regulatory T cells", "CD8 memory", "CD8 effector memory", "CD4 central memory",
    "CD4 effector memory", "CD8 cytotoxic",
}
LINEAR = "Linear (HC3), categorical age"
BETA = "Beta-binomial, categorical age"
FIG2I_LINEAR = "Fig. 2i - Linear"
FIG2I_BETA = "Fig. 2i - Beta-binomial"
INT_LINEAR = "Interactions - Linear, categorical age"
INT_BETA = "Interactions - Beta-binomial"


def count_sheet(counts):
    keys = ["grouping", "study", "sex", "age_group", "response"]
    descriptive = counts.loc[counts.cohort.eq("descriptive_53"), keys + ["n_patients"]]
    adjusted = counts.loc[counts.cohort.eq("model_52"), keys + ["n_patients"]]
    result = descriptive.merge(adjusted, on=keys, how="left", suffixes=("_53", "_52"), validate="one_to_one")
    result["n_patients_52"] = result["n_patients_52"].fillna(0).astype(int)
    totals = result.loc[result.grouping.eq("total"), ["n_patients_53", "n_patients_52"]]
    assert totals.to_numpy().tolist() == [[53, 52]]
    joint = result.loc[result.grouping.eq("study+sex+age_group+response"), totals.columns]
    assert joint.sum().tolist() == [53, 52]
    result["grouping"] = result["grouping"].str.replace("age_group", "age", regex=False).str.replace("+", " x ", regex=False).str.capitalize()
    result["study"] = result["study"].map(STUDIES).fillna("All")
    result["sex"] = result["sex"].map(SEX).fillna("All")
    return result.fillna("All").rename(columns={
        "grouping": "Grouping", "study": "Study", "sex": "Sex", "age_group": "Age group (years)",
        "response": "Response", "n_patients_53": "Descriptive cohort (n = 53)",
        "n_patients_52": "Model cohort (n = 52)",
    })


def effects(frame, model, family, test_column="p_two_sided"):
    beta = model == BETA
    scale = "Logit" if beta else "pp"
    return pd.DataFrame({
        "Model": model,
        "Cell type": frame["cell_type"],
        "Contrast": frame.contrast,
        "Status": frame.status,
        "Effect unit": "pp",
        "Effect": frame["predicted_difference_pp" if beta else "estimate_pp"],
        "95% CI lower": frame["predicted_ci95_lower_pp" if beta else "ci95_lower_pp"],
        "95% CI upper": frame["predicted_ci95_upper_pp" if beta else "ci95_upper_pp"],
        "Test scale": scale,
        "Logit estimate": frame["estimate_logit"] if beta else float("nan"),
        "95% logit CI lower": frame["ci95_lower_logit"] if beta else float("nan"),
        "95% logit CI upper": frame["ci95_upper_logit"] if beta else float("nan"),
        "Two-sided p": frame[test_column],
        "BH q": frame["q_BH"],
        "BH family": family,
        "Tests in BH family": frame.n_BH_tests,
    })


def response_sheet(linear, beta):
    results = []
    for response, family, linear_bh, beta_bh in [
        ("CR", "Fig2i", FIG2I_LINEAR, FIG2I_BETA),
        ("NR", "NR_exploratory", "", ""),
    ]:
        label = f"Women - men within {response}"
        linear_rows = linear.loc[linear.family.eq(family) & linear.contrast.eq(label)]
        beta_rows = beta.loc[beta.family.eq(family) & beta.contrast.eq(label)]
        if response == "NR" and (
            linear_rows.cell_type.tolist() != ["CD8 memory"] or beta_rows.cell_type.tolist() != ["CD8 memory"]
        ):
            raise ValueError("Expected one exploratory NR contrast for CD8 memory per model. Rerun the patient analysis.")
        result = pd.concat(
            [effects(linear_rows, LINEAR, linear_bh), effects(beta_rows, BETA, beta_bh)], ignore_index=True
        )
        counts = linear_rows.set_index("cell_type")[["n_A", "n_B"]].astype(int)
        result.insert(2, "Response", response)
        result.insert(3, "Women (n)", result["Cell type"].map(counts.n_A))
        result.insert(4, "Men (n)", result["Cell type"].map(counts.n_B))
        suffix = " (exploratory)" if response == "NR" else ""
        result["Contrast"] = f"Women - men within {response}{suffix}"
        results.append(result)
    return pd.concat(results, ignore_index=True)


def ed4e_sheet(linear):
    l = linear.loc[linear.family.eq("ED4e")]
    result = effects(l, LINEAR, "", "p_two_sided").drop(columns=[
        "Model", "Contrast", "Test scale", "Logit estimate", "95% logit CI lower", "95% logit CI upper",
        "BH q", "BH family", "Tests in BH family",
    ])
    strata = l.contrast.str.split(" | ", regex=False, expand=True)
    result.insert(0, "Sex", strata[1].map(SEX))
    result.insert(1, "Age group (years)", strata[2])
    result.insert(3, "CR patients", l.n_A.astype(int))
    result.insert(4, "NR patients", l.n_B.astype(int))
    result["Shown in panel"] = result["Cell type"].isin(ED4E_TYPES).map({True: "Yes", False: "No"})
    result["Studies with both responses"] = l.shared_studies.map(
        lambda sites: "; ".join(STUDIES[x] for x in sites.split("|"))
    )
    return result


def interaction_sheet(linear, beta):
    result = pd.concat([
        effects(linear.loc[linear.family.eq("interactions")], LINEAR, INT_LINEAR),
        effects(beta.loc[beta.family.eq("interactions")], BETA, INT_BETA),
    ], ignore_index=True)
    result["Contrast"] = result.Contrast.map({
        "(CR - NR) women - men": "Response x sex (women - men)",
        "(CR - NR) >60 - 40-60": "Response x age (>60 - 40-60)",
    })
    assert result.Contrast.notna().all()
    return result


def notes():
    return pd.DataFrame([
        ("Cohorts", "The descriptive cohort includes 53 patients. The 52-patient model cohort excludes the single patient from Li X. et al."),
        ("Contrasts", "Fig. 2i is women minus men within CR. Extended Data Fig. 4e is CR minus NR within each sex and age stratum."),
        ("Linear models", "Patient proportions with HC3 standard errors and fixed effects for study."),
        ("Beta-binomial model", "Tests and BH q values use the logit scale. Effects in pp are standardized predictions with delta-method 95% CIs."),
        ("Fig. 2i - Linear", "BH across 11 cell-type contrasts."),
        ("Fig. 2i - Beta-binomial", "BH across 9 estimable cell-type contrasts."),
        ("Extended Data Fig. 4e", "Two-sided p values and 95% CIs are nominal in the saved analysis."),
        ("Interactions - Linear, categorical age", "BH across response x sex and response x age, 22 tests in total."),
        ("Interactions - Beta-binomial", "BH across estimable response x sex and response x age contrasts, 18 tests in total."),
        ("Not estimable", "Apoptotic T cells and CD4 cytotoxic cells had separation in the beta-binomial model. Their estimates and p and q values are blank."),
        ("Abbreviations", "CR, complete response. NR, no response. pp, percentage points. BH, Benjamini-Hochberg."),
    ], columns=["Topic", "Supplementary Table 8"])


# %% Export the workbook

def write_xlsx(sheets, target):
    target.parent.mkdir(parents=True, exist_ok=True)
    with pd.ExcelWriter(target, engine="openpyxl") as writer:
        for name, data in sheets.items():
            data.to_excel(writer, sheet_name=name, index=False, na_rep="")
            sheet = writer.sheets[name]
            sheet.freeze_panes = "A2"
            if name != "Notes and BH families":
                sheet.auto_filter.ref = sheet.dimensions
            for i, col in enumerate(data.columns, start=1):
                label = sheet.cell(1, i)
                label.font = Font(bold=True)
                label.fill = PatternFill(fill_type="solid", fgColor="FFE8EEF4")
                text_width = max((len(v) for v in data[col].dropna() if isinstance(v, str)), default=0)
                sheet.column_dimensions[get_column_letter(i)].width = max(12, 3 + max(len(col), text_width))
                if col in {"Two-sided p", "BH q"}:
                    display = "0.00000"
                elif col == "Effect" or col.startswith(("95%", "Logit")):
                    display = "0.0000"
                else:
                    continue
                for row_no in range(2, len(data) + 2):
                    cell = sheet.cell(row_no, i)
                    if isinstance(cell.value, Real):
                        cell.number_format = display


# %% Command-line entry point

def main():
    parser = argparse.ArgumentParser(description="Export Supplementary Table 8 from saved CSV results.")
    parser.add_argument(
        "--project-dir",
        type=Path,
        default=os.environ.get("CART_ATLAS_PROJECT_DIR", str(_ARTICLE_DIR)),
        help="Root containing the composition CSVs and the supplementary workbook.",
    )
    inputs = {
        "counts": "IP_Composition_Stratum_Counts.csv",
        "linear": "IP_Composition_Linear_Contrasts.csv",
        "beta-binomial": "IP_Composition_Beta_Binomial_Contrasts.csv",
    }
    for name in inputs:
        env = f"CART_ATLAS_ST8_{name.replace('-', '_').upper()}_CSV"
        parser.add_argument(f"--{name}-csv", type=Path, default=os.environ.get(env), help=f"Input CSV (env: {env})")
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
    def read_input(name, filename):
        explicit = getattr(args, name.replace("-", "_") + "_csv")
        candidates = ((explicit.expanduser(),) if explicit else
                      (data_dir / filename, project_dir / "Input" / filename))
        for path in candidates:
            if path.is_file():
                return pd.read_csv(path)
        raise FileNotFoundError("Required input file does not exist. Checked: " + ", ".join(map(str, candidates)))

    counts, linear, beta = (read_input(name, filename) for name, filename in inputs.items())
    sheets = {
        "Notes and BH families": notes(),
        "Patient counts": count_sheet(counts),
        "Women vs men by response": response_sheet(linear, beta),
        "CR vs NR by stratum": ed4e_sheet(linear),
        "Interaction tests": interaction_sheet(linear, beta),
    }
    assert [len(frame) for frame in list(sheets.values())[-3:]] == [24, 44, 44]
    write_xlsx(sheets, data_dir / "Supplementary_Table_8.xlsx")


if __name__ == "__main__":
    main()

# %% End of script
