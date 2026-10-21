"""Audit the SI table exports after running analyse.ipynb (use conda env skzcam)."""

from pathlib import Path
import re

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[2]
PROCESSED = ROOT / "Data" / "processed"
STEMS = (
    "SI_Table-Atomization_AE_PP_Correction",
    "SI_Table-Atomization_Localization_Errors_LDAccECP",
    "SI_Table-Total_LDAccECP",
    "SI_Table-Atomization_TM_Jastrow_LDAccECP",
)
DIMERS = ("h2", "ch", "cf", "nh", "oh", "hf", "n2", "co", "cn", "no", "o2", "f2")
ATOMS = {
    "h2": ("h", "h"), "ch": ("c", "h"), "cf": ("c", "f"),
    "nh": ("n", "h"), "oh": ("o", "h"), "hf": ("h", "f"),
    "n2": ("n", "n"), "co": ("c", "o"), "cn": ("c", "n"),
    "no": ("n", "o"), "o2": ("o", "o"), "f2": ("f", "f"),
}
EV_TO_KCAL = 23.06054783061903
HA_TO_KCAL = 27.211386245988 * EV_TO_KCAL

for stem, expected_rows in zip(STEMS, (12, 12, 32, 12)):
    text = (ROOT / "Tables" / f"{stem}.tex").read_text()
    body = text.split(r"\midrule", 1)[1].split(r"\bottomrule", 1)[0]
    assert body.count(r"\\") == expected_rows, (stem, "table row count")
    assert text.count("$") % 2 == 0, (stem, "unpaired math delimiter")
    assert r"\label{" in text and r"\begin{adjustbox}" in text
    if stem == "SI_Table-Total_LDAccECP":
        assert not re.search(r"^H &", body, flags=re.MULTILINE)
        assert r"H$_2$ &" in body
    if "Atomization" in stem:
        values = re.findall(r"(?<![\w.])-?\d+\.\d+(?![\d.])", body)
        assert values and all(len(value.split(".")[1]) == 2 for value in values)
        assert "-0.00" not in values

ae_pp = pd.read_csv(PROCESSED / f"{STEMS[0]}.csv")
assert tuple(ae_pp["dimer"]) == DIMERS
assert (ae_pp["standard_error_kcal_mol"] > 0).all()
for pp in ("ccECP", "eCEPP", "BFD"):
    np.testing.assert_allclose(
        ae_pp[f"{pp}_corrected_AE_DMC_kcal_mol"],
        ae_pp["AE_DMC_kcal_mol"] + ae_pp[f"{pp}_correction_kcal_mol"],
        atol=1e-12, rtol=0,
    )
    np.testing.assert_allclose(
        ae_pp[f"{pp}_correction_kcal_mol"],
        ae_pp[f"AE_to_{pp}_CCSDT_CBS_correction_eV"] * EV_TO_KCAL,
        atol=1e-12, rtol=0,
    )

total = pd.read_csv(PROCESSED / f"{STEMS[2]}.csv")
assert len(total) == 85 and not total.duplicated(["system", "method"]).any()
assert set(total["system"]) == set(DIMERS) | {"h", "c", "n", "o", "f"}
assert set(total["method"]) == {"AE-DMC", "LA", "TM", "DLA", "DTM"}
assert (total["local_energy_variance_Ha2"] >= 0).all()
assert (total["variance_standard_error_Ha2"] >= 0).all()
for _, row in total.iterrows():
    if row["source"] == "exact hydrogen atom":
        assert row["energy_Ha"] == -0.5 and row["local_energy_variance_Ha2"] == 0
        continue
    path = ROOT / row["source"]
    with path.open() as handle:
        header = next(
            line[1:].split() for line in handle
            if line.startswith("#") and line[1:].split()[0].lower() == "index"
        )
    values = np.loadtxt(path)
    weights = values[:, header.index("BlockWeight")]
    energy = np.average(values[:, header.index("LocalEnergy")], weights=weights)
    second = np.average(values[:, header.index("LocalEnergy_sq")], weights=weights)
    np.testing.assert_allclose(row["energy_Ha"], energy, atol=1e-10, rtol=0)
    np.testing.assert_allclose(row["local_energy_variance_Ha2"], second-energy**2, atol=1e-10, rtol=0)

localization = pd.read_csv(PROCESSED / f"{STEMS[1]}.csv")
assert len(localization) == 48 and not localization.duplicated(["dimer", "method"]).any()
energy_index = total.set_index(["system", "method"])
for _, row in localization.iterrows():
    dimer, method = row["dimer"], row["method"]
    atom_a, atom_b = ATOMS[dimer]
    a, b, molecule = [energy_index.loc[(system, method)] for system in (atom_a, atom_b, dimer)]
    expected = (a["energy_Ha"] + b["energy_Ha"] - molecule["energy_Ha"]) * HA_TO_KCAL
    if atom_a == atom_b:
        uncertainty = np.hypot(2*a["standard_error_Ha"], molecule["standard_error_Ha"])
    else:
        uncertainty = np.sqrt(a["standard_error_Ha"]**2 + b["standard_error_Ha"]**2 + molecule["standard_error_Ha"]**2)
    np.testing.assert_allclose(row["atomization_energy_kcal_mol"], expected, atol=1e-10, rtol=0)
    np.testing.assert_allclose(row["standard_error_kcal_mol"], uncertainty*HA_TO_KCAL, atol=1e-12, rtol=0)
    assert row["timestep_Ha^-1"] == (0.03 if method == "LA" else 0.003)

jastrow = pd.read_csv(PROCESSED / f"{STEMS[3]}.csv")
ranges = pd.read_csv(PROCESSED / f"{STEMS[3]}_Ranges.csv").set_index("dimer")
assert len(jastrow) == 60 and not jastrow.duplicated(["dimer", "treatment"]).any()
assert set(jastrow["treatment"]) == {
    "QMCPACK J2", "QMCPACK J3", "TurboRVB Exp J3",
    "TurboRVB Pade J3", "TurboRVB Exp J3+J4",
}
for dimer in DIMERS:
    group = jastrow.loc[jastrow["dimer"].eq(dimer)].set_index("treatment")
    for program in ("QMCPACK", "TurboRVB"):
        estimates = group.loc[group["program"].eq(program), "atomization_energy_kcal_mol"]
        np.testing.assert_allclose(ranges.loc[dimer, f"{program}_range_kcal_mol"], estimates.max()-estimates.min(), atol=1e-10, rtol=0)
    exp3, spline3 = group.loc["TurboRVB Exp J3"], group.loc["QMCPACK J3"]
    np.testing.assert_allclose(
        ranges.loc[dimer, "exp3_minus_spline3_kcal_mol"],
        exp3["atomization_energy_kcal_mol"]-spline3["atomization_energy_kcal_mol"],
        atol=1e-10, rtol=0,
    )
    np.testing.assert_allclose(
        ranges.loc[dimer, "difference_standard_error_kcal_mol"],
        np.hypot(exp3["standard_error_kcal_mol"], spline3["standard_error_kcal_mol"]),
        atol=1e-12, rtol=0,
    )
    assert group.loc["TurboRVB Exp J3+J4", "atomic_reference_treatment"] == "TurboRVB Exp J3"

print("PASS: four LaTeX tables, 12 dimers, 85 total-energy/variance records, five TM treatments.")
print("PASS: all atomization-table values and uncertainties are formatted to two decimal places.")
print("PASS: weighted second moments, homonuclear uncertainties, correction signs, ranges and inter-code differences.")
