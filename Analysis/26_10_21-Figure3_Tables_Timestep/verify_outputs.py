"""Audit the Figure 3 table values and revised timestep windows (use skzcam)."""

import json
from pathlib import Path
import re
import subprocess

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[2]
WORK = Path(__file__).resolve().parent
PROCESSED = ROOT / "Data/processed"
FACTOR = 23.06054783061903
DIMERS = ("h2", "ch", "cf", "nh", "oh", "hf", "n2", "co", "cn", "no", "o2", "f2")
METHODS = ("LA", "TM", "DLA", "DTM")
CONFIGURATIONS = {
    "wB97M-V//ccECP": "SI_Table-Atomization_Localization_Errors_wB97MVccECP",
    "LDA//BFD": "SI_Table-Atomization_Localization_Errors_LDABFD",
    "LDA//eCEPP": "SI_Table-Atomization_Localization_Errors_LDAeCEPP",
}
comparison = pd.read_csv(PROCESSED / "Figure_3_trial_pseudopotential_localization_errors.csv")
assert len(comparison) == 192
assert not comparison.duplicated(["configuration", "method", "dimer"]).any()

for name, stem in CONFIGURATIONS.items():
    data = pd.read_csv(PROCESSED / f"{stem}.csv")
    source = comparison.loc[comparison.configuration.eq(name)]
    assert len(data) == 48
    for column in source.columns:
        pd.testing.assert_series_equal(data[column], source[column].reset_index(drop=True), check_names=False)
    np.testing.assert_allclose(data.atomization_energy_kcal_mol, data.atomization_energy_eV * FACTOR)
    np.testing.assert_allclose(data.standard_error_kcal_mol, data.standard_error_eV * FACTOR)
    np.testing.assert_allclose(data.corrected_AE_DMC_reference_kcal_mol, data.corrected_AE_DMC_reference_eV * FACTOR)
    np.testing.assert_allclose(data.reference_standard_error_kcal_mol, data.AE_DMC_standard_error_eV * FACTOR)
    np.testing.assert_allclose(
        data.signed_error_kcal_mol,
        data.atomization_energy_kcal_mol - data.corrected_AE_DMC_reference_kcal_mol,
        atol=1e-12,
    )
    np.testing.assert_allclose(
        data.error_standard_error_kcal_mol,
        np.hypot(data.standard_error_kcal_mol, data.reference_standard_error_kcal_mol),
    )
    text = (ROOT / "Tables" / f"{stem}.tex").read_text()
    body = text.split(r"\midrule", 1)[1].split(r"\bottomrule", 1)[0]
    rows = body.strip().splitlines()
    assert len(rows) == 12
    indexed = data.set_index(["dimer", "method"])
    for dimer, line in zip(DIMERS, rows):
        numbers = re.findall(r"(?<![\w.])-?\d+\.\d+(?![\d.])", line.replace(r"\pm", " "))
        expected = []
        for method in METHODS:
            row = indexed.loc[(dimer, method)]
            expected += [row.atomization_energy_kcal_mol, row.standard_error_kcal_mol]
            assert row["timestep_Ha^-1"] == (0.03 if method == "LA" else 0.003)
        row = indexed.loc[(dimer, "LA")]
        expected += [row.corrected_AE_DMC_reference_kcal_mol, row.reference_standard_error_kcal_mol]
        assert numbers == [f"{value:.2f}".replace("-0.00", "0.00") for value in expected]

metrics = pd.read_csv(PROCESSED / "SI_Table-Figure3_Error_Metrics.csv")
plotted = pd.read_csv(ROOT / "Tables/Figure_3_trial_pseudopotential_metrics.csv").set_index(["configuration", "method"])
assert len(metrics) == 16
for _, row in metrics.iterrows():
    errors = comparison.loc[
        comparison.configuration.eq(row.configuration) & comparison.method.eq(row.method),
        "signed_error_meV",
    ].to_numpy() * FACTOR / 1000
    assert len(errors) == row.n_dimers == 12
    for column, old, expected in (
        ("MAE_kcal_mol", "MAD_kcal_mol", np.abs(errors).mean()),
        ("RMSE_kcal_mol", "RMSE_kcal_mol", np.sqrt(np.mean(errors**2))),
        ("MSE_kcal_mol", "MSD_kcal_mol", errors.mean()),
    ):
        np.testing.assert_allclose(row[column], expected, atol=1e-12)
        np.testing.assert_allclose(row[column], plotted.loc[(row.configuration, row.method), old], atol=1e-12)
body = (ROOT / "Tables/SI_Table-Figure3_Error_Metrics.tex").read_text().split(r"\midrule")[1].split(r"\bottomrule")[0]
for line, (_, row) in zip(body.strip().splitlines(), metrics.iterrows()):
    values = re.findall(r"(?<![\w.])-?\d+\.\d+(?![\d.])", line)
    expected = [row.MAE_kcal_mol, row.RMSE_kcal_mol, row.MSE_kcal_mol]
    assert values == [f"{value:.2f}".replace("-0.00", "0.00") for value in expected]

checks = json.loads((WORK / "plot_checks.json").read_text())
for stem, panels in checks.items():
    assert len(panels) == 12
    data = pd.read_csv(PROCESSED / f"{stem}_plotted.csv")
    assert data.run_complete.all()
    for panel in panels:
        selected = data.loc[data.dimer.eq(panel["dimer"])].sort_values("timestep_Ha^-1")
        half_range = 2.0 if stem.endswith("Localization") else 1.5
        np.testing.assert_allclose(np.diff(panel["ylim"]), [2 * half_range])
        if stem.endswith("Localization"):
            final = selected.groupby("method", sort=False).head(1)
            center = final.atomization_energy_kcal_mol.mean()
            expected = [f"{value:.2f}" for value in final.atomization_energy_kcal_mol]
            assert sorted(panel["annotations"]) == sorted(expected)
            assert 0.003 in panel["xticks"] and 0.03 in panel["xticks"]
            assert len(final) == 4 and (selected["timestep_Ha^-1"] >= 0.003).all()
        else:
            center = selected.iloc[0].atomization_energy_kcal_mol
            used = selected.loc[np.isclose(selected["timestep_Ha^-1"], 0.0003)].iloc[0]
            assert panel["annotations"] == [f"{used.atomization_energy_kcal_mol:.2f}"]
            assert 0.0001 in panel["xticks"] and 0.0003 in panel["xticks"]
        np.testing.assert_allclose(panel["ylim"], [center - half_range, center + half_range])
    info = subprocess.run(["pdfinfo", str(ROOT / "Figures" / f"{stem}.pdf")], check=True, capture_output=True, text=True).stdout
    match = re.search(r"Page size:\s+([0-9.]+) x ([0-9.]+) pts", info)
    assert match and re.search(r"Pages:\s+1\b", info)
    np.testing.assert_allclose([float(match[1]), float(match[2])], [6.7 * 72, 7.0 * 72], atol=0.02)

print("PASS: 144 additional atomization estimates and references; all table values rounded to two decimals.")
print("PASS: all 16 Figure 3 metrics match the unrounded plotted data, including signed MSE.")
print("PASS: localization +/-2 and AE +/-1.5 kcal/mol windows, all 60 endpoint labels, decimal ticks, complete-run filtering, and 6.7 x 7 inch size.")
