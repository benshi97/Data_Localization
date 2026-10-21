"""Redraw the inline two-panel Figure 3 in skzcam; optionally copy it to Paper."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys

import numpy as np
import pandas as pd
from IPython.utils.capture import capture_output


ROOT = Path(__file__).resolve().parents[2]
WORK = Path(__file__).resolve().parent
PAPER = ROOT.parent / "Paper"
STEM = "Figure_3_trial_pseudopotential_error_metrics"
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--publish", action="store_true", help="Update only the local Paper figure assets")
args = parser.parse_args()
os.chdir(ROOT)
sys.path.insert(0, str(ROOT))
os.environ.setdefault("MPLCONFIGDIR", "/tmp/data-localization-matplotlib")

preserved = [
    ROOT / "Tables/Figure_3_trial_pseudopotential_metrics.csv",
    PAPER / "main.tex", PAPER / "si.tex", PAPER / "references.bib",
]
before = {path: hashlib.sha256(path.read_bytes()).hexdigest() for path in preserved}
notebook = json.loads((ROOT / "analyse.ipynb").read_text())
cells = {cell["id"]: "".join(cell["source"]) for cell in notebook["cells"]}
namespace = {"__name__": "__main__"}
with capture_output():
    exec(compile(cells["setup-code"], "setup-code", "exec"), namespace)
    exec(compile(cells["ccecp-code"].split("ccecp_energy_rows =", 1)[0], "constants", "exec"), namespace)
    exec(compile(cells["plot-code"].split("fig, axes =", 1)[0], "display-labels", "exec"), namespace)
    # Read the original QZ/5Z outputs for all four Hamiltonians.
    exec(compile(cells["cc-code"], "cc-code", "exec"), namespace)
    namespace["figure3_metrics"] = pd.read_csv(preserved[0])
    namespace["FIGURE3_CONFIGURATION_ORDER"] = (
        "wB97M-V//ccECP", "LDA//ccECP", "LDA//BFD", "LDA//eCEPP",
    )
    exec(compile(cells["figure3-plot-code"], "figure3-plot-code", "exec"), namespace)
print("Redrew Figure 3 from the inline notebook cell.", flush=True)

data = namespace["figure3_pp_data"]
assert len(data) == 36 and not data.duplicated(["dimer", "pseudopotential"]).any()
assert tuple(data.pseudopotential.drop_duplicates()) == ("ccECP", "BFD", "eCEPP")
np.testing.assert_allclose(
    data.pseudopotential_error_eV,
    data.PP_CCSDT_CBS_atomization_eV - data.AE_CCSDT_CBS_atomization_eV,
    atol=1e-12, rtol=0,
)
reference = pd.read_csv(ROOT / "Data/processed/SI_Table-Atomization_AE_PP_Correction.csv").set_index("dimer")
for pp, group in data.groupby("pseudopotential", sort=False):
    np.testing.assert_allclose(
        group.pseudopotential_error_kcal_mol,
        reference.loc[group.dimer, f"{pp}_correction_kcal_mol"],
        atol=1e-10, rtol=0,
    )

fig = namespace["fig"]
assert len(fig.axes) == 2
upper, lower = fig.axes
assert len(lower.collections) == 0 and len(lower.patches) == 36
assert len(lower.containers) == 3
assert [tick.get_text() for tick in lower.get_xticklabels()] == [
    namespace["DISPLAY_LABELS"][dimer] for dimer in namespace["DIMERS"]
]
assert "Mean" not in [tick.get_text() for tick in lower.get_xticklabels()]
for pp, offset, container in zip(
    namespace["FIGURE3_PP_ORDER"], namespace["pp_offsets"], lower.containers,
):
    selected = data.loc[data.pseudopotential.eq(pp)].set_index("dimer").loc[list(namespace["DIMERS"])]
    assert len(container.patches) == 12
    np.testing.assert_allclose(
        [bar.get_x() + 0.5 * bar.get_width() for bar in container.patches],
        np.arange(12) + offset,
    )
    np.testing.assert_allclose(
        [bar.get_height() for bar in container.patches], selected.pseudopotential_error_kcal_mol,
    )
    np.testing.assert_allclose(
        [bar.get_width() for bar in container.patches], namespace["pp_bar_width"],
    )

# The existing nested metric bars must retain every plotted height.
assert len(upper.patches) == 64
indexed = namespace["figure3_metrics"].set_index(["configuration", "method"])
for i, name in enumerate(namespace["FIGURE3_CONFIGURATION_ORDER"]):
    selected = indexed.loc[[(name, method) for method in namespace["METHODS"]]]
    heights = [patch.get_height() for patch in upper.patches[i * 16:(i + 1) * 16]]
    np.testing.assert_allclose(heights[:4], selected.RMSE_kcal_mol)
    np.testing.assert_allclose(heights[4:8], selected.MAD_kcal_mol)
    np.testing.assert_allclose(heights[8::2], np.abs(selected.MSD_kcal_mol))

info = subprocess.run(
    ["pdfinfo", str(ROOT / "Figures" / f"{STEM}.pdf")],
    check=True, capture_output=True, text=True,
).stdout
match = re.search(r"Page size:\s+([0-9.]+) x ([0-9.]+) pts", info)
assert match and re.search(r"Pages:\s+1\b", info)
np.testing.assert_allclose([float(match[1]), float(match[2])], [3.35 * 72, 6.0 * 72], atol=0.02)
assert all(hashlib.sha256(path.read_bytes()).hexdigest() == value for path, value in before.items())

subprocess.run(
    ["pdftoppm", "-png", "-scale-to", "1900",
     str(ROOT / "Figures" / f"{STEM}.pdf"), str(WORK / STEM)],
    check=True, capture_output=True,
)
if args.publish:
    for suffix in (".pdf", ".png", ".pgf"):
        source = ROOT / "Figures" / f"{STEM}{suffix}"
        destination = PAPER / "Figures" / source.name
        shutil.copy2(source, destination)
        assert source.read_bytes() == destination.read_bytes()
(WORK / "verification.json").write_text(json.dumps({
    "size_inches": list(fig.get_size_inches()),
    "panels": len(fig.axes), "pp_bars": len(data),
    "pp_sign_convention": "PP minus AE UCCSD(T)/CBS atomization energy",
    "mean_column": False, "metric_bar_heights_unchanged": True,
    "protected_source_hashes": {str(path): value for path, value in before.items()},
    "local_Paper_assets_updated": args.publish,
}, indent=2) + "\n")
print("PASS: 36 grouped PP-minus-AE bars match the existing corrections; no mean column.")
print("PASS: all upper-panel metrics and manuscript sources are unchanged; exact 3.35 x 6.0 inch PDF.")
