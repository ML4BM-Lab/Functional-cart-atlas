###############################################################################
###############################################################################

# Program: 2I.py
# Author: Sergio Cámara Peña
# Date: 06/03/2025
# Version: FINAL
# Additional info: Run IP_Composition_Patient_Analysis.py first with the same --project-dir.
# Machine: Margaret

###############################################################################
###############################################################################

# %% Command-line and environment path configuration

import argparse
import os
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
    help="Root containing the repository-relative input and figure subdirectories.",
)
_path_parser.add_argument(
    "--contrasts-csv",
    default=os.environ.get("CART_ATLAS_FIG2I_CSV"),
    help="Beta-binomial contrast CSV (default: Resultados_Figuras/Data/IP_Composition_Beta_Binomial_Contrasts.csv).",
)
_path_args, _unknown_path_args = _path_parser.parse_known_args()
project_dir = Path(_path_args.project_dir).expanduser().resolve()
if not project_dir.is_dir():
    raise FileNotFoundError(
        f"Project directory does not exist: {project_dir}. "
        "Set --project-dir or CART_ATLAS_PROJECT_DIR."
    )

def _require_path(*paths):
    for path in paths:
        if path.is_file():
            return path
    raise FileNotFoundError("Required input file does not exist. Checked: " + ", ".join(map(str, paths)))


def _output_path(directory, filename):
    directory.mkdir(parents=True, exist_ok=True)
    return directory / filename

# %% Load libraries
import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.lines import Line2D

# %% Read and prepare the adjusted contrasts
data_dir = project_dir / "Resultados_Figuras" / "Data"
if _path_args.contrasts_csv:
    contrast_path = _require_path(Path(_path_args.contrasts_csv).expanduser())
else:
    filename = "IP_Composition_Beta_Binomial_Contrasts.csv"
    contrast_path = _require_path(data_dir / filename, project_dir / "Input" / filename)

results = pd.read_csv(contrast_path)
results = results.loc[
    results["family"].eq("Fig2i") & results["contrast"].eq("Women - men within CR")
].set_index("cell_type", verify_integrity=True)
results = results.loc[results["status"].eq("Estimable")].sort_values("predicted_difference_pp")
plot_columns = ["predicted_difference_pp", "predicted_ci95_lower_pp", "predicted_ci95_upper_pp", "q_BH"]
if results.empty or results[plot_columns].isna().any().any():
    raise ValueError("Missing estimates, confidence limits, or BH q values for Fig. 2i.")

# %% Plot the adjusted composition contrast within CR
colors = {True: "#8B0000", False: "#808080"}
plt.rcParams["pdf.fonttype"] = 42
fig, ax = plt.subplots(figsize=(10, 8))
for position, row in enumerate(results.itertuples()):
    effect = row.predicted_difference_pp
    ax.errorbar(
        effect,
        position,
        xerr=[[effect - row.predicted_ci95_lower_pp], [row.predicted_ci95_upper_pp - effect]],
        fmt="o",
        color=colors[row.q_BH < 0.05],
        markersize=7,
        elinewidth=1.4,
        zorder=3,
    )

ax.set_yticks(range(len(results)), results.index)
ax.set_ylabel("Cell Type")
ax.set_xlabel("Adjusted difference (women - men, percentage points)")
ax.set_title("Complete responders")
ax.xaxis.grid(True, color="#b0b0b0", linewidth=0.6)
ax.axvline(0, color="black", linestyle="--", linewidth=1)
ax.legend(
    handles=[
        Line2D([], [], marker="o", linestyle="none", color=colors[True], label="BH q < 0.05"),
        Line2D([], [], marker="o", linestyle="none", color=colors[False], label="BH q ≥ 0.05"),
    ],
    loc="center left",
    bbox_to_anchor=(1, 0.5),
)

# %% Save Fig. 2i
figures_dir = project_dir / "Resultados_Figuras" / "Figura_2"
fig.savefig(
    _output_path(figures_dir, "2I_BetaBinomial_F_CR_vs_M_CR.pdf"),
    bbox_inches="tight",
    dpi=300,
)

# %% End of script
