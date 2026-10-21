"""Audit named SI figure data/exports after running analyse.ipynb in skzcam."""

from pathlib import Path
import re
import subprocess

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[2]
PROCESSED = ROOT / "Data" / "processed"
DIMERS = ("h2", "ch", "cf", "nh", "oh", "hf", "n2", "co", "cn", "no", "o2", "f2")
ATOMS = {
    "h2": ("h", "h"), "ch": ("c", "h"), "cf": ("c", "f"),
    "nh": ("n", "h"), "oh": ("o", "h"), "hf": ("h", "f"),
    "n2": ("n", "n"), "co": ("c", "o"), "cn": ("c", "n"),
    "no": ("n", "o"), "o2": ("o", "o"), "f2": ("f", "f"),
}
HA_TO_KCAL = 27.211386245988 * 23.06054783061903
STEMS = (
    "SI_Figure-Timestep_Localization",
    "SI_Figure-Timestep_AE",
    "SI_Figure-TM_Jastrow",
    "SI_Figure-TM_DTM_N2_Jastrow",
)

energies = pd.read_csv(PROCESSED / "SI_Figure-Timestep_system_energies.csv")
index = energies.set_index(["configuration", "system", "method", "timestep_Ha^-1"])
assert not index.index.duplicated().any()
for _, row in energies.iterrows():
    if row["source"] == "exact hydrogen atom":
        assert row["configuration"] == "LDA_AE" and row["system"] == "h"
        assert row["energy_Ha"] == -0.5 and row["standard_error_Ha"] == 0
        continue
    path = ROOT / row["source"]
    with path.open() as handle:
        header = next(
            line[1:].split() for line in handle if line.startswith("#")
            and line[1:].split() and line[1:].split()[0].lower() == "index"
        )
    scalar = np.loadtxt(path, ndmin=2)
    assert scalar.shape[0] == row["n_blocks"]
    expected = np.average(
        scalar[:, header.index("LocalEnergy")],
        weights=scalar[:, header.index("BlockWeight")],
    )
    np.testing.assert_allclose(row["energy_Ha"], expected, atol=1e-10, rtol=0)
    assert row["run_complete"] == (row["n_blocks"] == 60)

for stem, count in zip(STEMS[:2], (478, 108)):
    data = pd.read_csv(PROCESSED / f"{stem}.csv")
    assert len(data) == count and set(data["dimer"]) == set(DIMERS)
    assert not data.duplicated(["dimer", "method", "timestep_Ha^-1"]).any()
    assert np.isfinite(data[["atomization_energy_kcal_mol", "standard_error_kcal_mol"]]).all().all()
    assert (data["standard_error_kcal_mol"] > 0).all()
    for _, row in data.iterrows():
        atom_a, atom_b = ATOMS[row["dimer"]]
        molecule, a, b = [
            index.loc[(row["configuration"], system, row["method"], row["timestep_Ha^-1"])]
            for system in (row["dimer"], atom_a, atom_b)
        ]
        expected = (a["energy_Ha"] + b["energy_Ha"] - molecule["energy_Ha"]) * HA_TO_KCAL
        if atom_a == atom_b:
            uncertainty = np.hypot(2*a["standard_error_Ha"], molecule["standard_error_Ha"])
        else:
            uncertainty = np.sqrt(
                a["standard_error_Ha"]**2 + b["standard_error_Ha"]**2
                + molecule["standard_error_Ha"]**2
            )
        np.testing.assert_allclose(row["atomization_energy_kcal_mol"], expected, atol=1e-10, rtol=0)
        np.testing.assert_allclose(row["standard_error_kcal_mol"], uncertainty*HA_TO_KCAL, atol=1e-12, rtol=0)
        assert row["run_complete"] == bool(molecule["run_complete"] and a["run_complete"] and b["run_complete"])

localization = pd.read_csv(PROCESSED / f"{STEMS[0]}.csv").set_index(["dimer", "method", "timestep_Ha^-1"])
plotted = pd.read_csv(PROCESSED / f"{STEMS[0]}_plotted.csv").set_index(["dimer", "method", "timestep_Ha^-1"])
expected_plotted = localization.loc[
    localization["run_complete"]
    & (localization.index.get_level_values("timestep_Ha^-1") >= 0.003)
    & (
        (localization.index.get_level_values("method") != "LA")
        | (localization.index.get_level_values("timestep_Ha^-1") >= 0.03)
    )
]
pd.testing.assert_frame_equal(plotted, expected_plotted)
assert len(plotted) == 396 and plotted["run_complete"].all()
assert (plotted.index.get_level_values("timestep_Ha^-1") >= 0.003).all()
assert (plotted.xs("LA", level="method").index.get_level_values("timestep_Ha^-1") >= 0.03).all()
assert all(len(plotted.xs(method, level="method")) == 108 for method in ("TM", "DLA", "DTM"))
main = pd.read_csv(PROCESSED / "Figure_1_LDA_ccECP_localization_errors.csv")
for _, row in main.iterrows():
    selected = localization.loc[(row["dimer"], row["method"], row["timestep_Ha^-1"])]
    np.testing.assert_allclose(selected["atomization_energy_kcal_mol"], row["atomization_energy_eV"]*23.06054783061903, atol=1e-10, rtol=0)
    np.testing.assert_allclose(selected["standard_error_kcal_mol"], row["standard_error_eV"]*23.06054783061903, atol=1e-12, rtol=0)

ae = pd.read_csv(PROCESSED / f"{STEMS[1]}.csv").set_index(["dimer", "timestep_Ha^-1"])
ae_plotted = pd.read_csv(PROCESSED / f"{STEMS[1]}_plotted.csv").set_index(["dimer", "timestep_Ha^-1"])
pd.testing.assert_frame_equal(ae_plotted, ae.loc[ae["run_complete"]])
assert len(ae_plotted) == 101 and ae_plotted["run_complete"].all()
reference = pd.read_csv(PROCESSED / "SI_Table-Atomization_AE_PP_Correction.csv")
for _, row in reference.iterrows():
    np.testing.assert_allclose(ae.loc[(row["dimer"], 0.0003), "atomization_energy_kcal_mol"], row["AE_DMC_kcal_mol"], atol=1e-10, rtol=0)

omitted = pd.read_csv(PROCESSED / "SI_Figure-Timestep_omitted.csv")
assert set(omitted["system"]) == {"ch", "nh"}
assert set(omitted["method"]) == {"LA"}
assert (omitted["timestep_Ha^-1"] == 0.001).all()

tm = pd.read_csv(PROCESSED / f"{STEMS[2]}.csv")
n2 = pd.read_csv(PROCESSED / f"{STEMS[3]}.csv")
assert len(tm) == 60 and set(tm["dimer"]) == set(DIMERS)
assert len(n2) == 10 and set(n2["localization"]) == {"TM", "DTM"}
assert tm.groupby("dimer")["treatment"].nunique().eq(5).all()
assert n2.groupby("localization")["variant"].nunique().eq(5).all()
table_tm = pd.read_csv(PROCESSED / "SI_Table-Atomization_TM_Jastrow_LDAccECP.csv")
comparison = tm.merge(table_tm, on=["dimer", "treatment"], validate="one_to_one", suffixes=("_figure", "_table"))
np.testing.assert_allclose(comparison["atomization_energy_eV_figure"], comparison["atomization_energy_eV_table"], atol=1e-12, rtol=0)
for _, row in n2.loc[n2["localization"].eq("TM")].iterrows():
    expected = tm.loc[tm["dimer"].eq("n2") & tm["treatment"].eq(row["variant"])].iloc[0]
    np.testing.assert_allclose(row["signed_error_meV"], expected["signed_error_meV"], atol=1e-10, rtol=0)

for stem, inches in zip(STEMS, ((6.7, 7.0), (6.7, 7.0), (6.7, 7.0), (3.365, 3.2))):
    for suffix in (".pdf", ".png", ".pgf"):
        assert (ROOT / "Figures" / f"{stem}{suffix}").stat().st_size > 0
    info = subprocess.run(["pdfinfo", str(ROOT / "Figures" / f"{stem}.pdf")], check=True, capture_output=True, text=True).stdout
    match = re.search(r"Page size:\s+([0-9.]+) x ([0-9.]+) pts", info)
    assert match is not None and re.search(r"Pages:\s+1\b", info)
    np.testing.assert_allclose([float(match[1]), float(match[2])], np.array(inches)*72, atol=0.02, rtol=0)

assert not list((ROOT / "Figures").glob("Figure_S1_*"))
assert not list((ROOT / "Figures").glob("Figure_S2_*"))
n2_pgf = (ROOT / "Figures" / f"{STEMS[3]}.pgf").read_text()
assert r"J^{\mathrm{exp4}}" in n2_pgf
assert r"J^{\mathrm{exp3+4}}" not in n2_pgf

print("PASS: four PDF/PNG/PGF exports with exact intended dimensions.")
print("PASS: full scans retain 478 localization and 108 AE points; plots use 396 and 101 complete-run points, with localization >=0.003 and LA >=0.03.")
print("PASS: 60 TM/Jastrow points and 10 N2 points are unchanged.")
print("PASS: matched-timestep atomic references, weighted means, homonuclear uncertainties and partial-run flags.")
print("PASS: main-figure/table consistency; invalid CH/LA and NH/LA points excluded without finite-prefix salvage.")
