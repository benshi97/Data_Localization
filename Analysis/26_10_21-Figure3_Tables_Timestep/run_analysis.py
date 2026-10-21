"""Rerun the inline notebook analysis and build the new table previews in skzcam.

Use --prepare-only for the first pass (including standalone compiler-check
sources), then --previews-only after checking those sources. --publish copies
only the new tables and the two revised timestep figures into the sibling Paper.
"""

import argparse
import ast
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys


ROOT = Path(__file__).resolve().parents[2]
WORK = Path(__file__).resolve().parent
PAPER = ROOT.parent / "Paper"
STEMS = (
    "SI_Table-Atomization_Localization_Errors_wB97MVccECP",
    "SI_Table-Atomization_Localization_Errors_LDABFD",
    "SI_Table-Atomization_Localization_Errors_LDAeCEPP",
    "SI_Table-Figure3_Error_Metrics",
)
FIGURES = ("SI_Figure-Timestep_Localization", "SI_Figure-Timestep_AE")

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--prepare-only", action="store_true")
parser.add_argument("--previews-only", action="store_true")
parser.add_argument("--publish", action="store_true")
parser.add_argument("--ae-only", action="store_true", help="Redraw only the AE figure from the saved full scan")
args = parser.parse_args()
os.chdir(ROOT)
sys.path.insert(0, str(ROOT))
os.environ.setdefault("MPLCONFIGDIR", "/tmp/data-localization-matplotlib")

if not args.previews_only:
    from IPython.utils.capture import capture_output

    notebook = json.loads((ROOT / "analyse.ipynb").read_text())
    cells = {cell["id"]: "".join(cell["source"]) for cell in notebook["cells"]}
    namespace = {"__name__": "__main__"}
    report = json.loads((WORK / "plot_checks.json").read_text()) if args.ae_only else {}
    cell_ids = (
        "setup-code", "ccecp-code", "ccecp-ae-code", "ae-code", "cc-code",
        "figure3-dmc-code", "figure3-metrics-code", "si-figure3-tables-code",
        "si-timestep-analysis-code", "si-timestep-localization-plot-code",
        "si-timestep-ae-plot-code",
    )
    if args.ae_only:
        cell_ids = ("setup-code", "si-timestep-ae-plot-code")
    for cell_id in cell_ids:
        if cell_id == "si-timestep-ae-plot-code" and args.ae_only:
            from matplotlib.lines import Line2D
            namespace["Line2D"] = Line2D
            exec(compile(cells["plot-code"].split("fig, axes =", 1)[0], "plot-style", "exec"), namespace)
            namespace["DIMERS"] = tuple(namespace["DISPLAY_LABELS"])
            namespace["si_timestep_ae_data"] = namespace["pd"].read_csv(
                ROOT / "Data/processed/SI_Figure-Timestep_AE.csv"
            )
            namespace["si_timestep_bbox"] = namespace["mpl"].transforms.Bbox.from_bounds(0, 0, 6.7, 7.0)
        if cell_id == "si-figure3-tables-code":
            # Reuse the notebook's display labels/colors without making Figure 1.
            exec(compile(cells["plot-code"].split("fig, axes =", 1)[0], "plot-style", "exec"), namespace)
            table_assignment = next(
                node for node in ast.parse(cells["si-ae-pp-table-code"]).body
                if isinstance(node, ast.Assign)
                and any(isinstance(target, ast.Name) and target.id == "SI_TABLE_FILES" for target in node.targets)
            )
            namespace["SI_TABLE_FILES"] = ast.literal_eval(table_assignment.value)
        if cell_id == "si-timestep-localization-plot-code":
            from matplotlib.lines import Line2D
            namespace["Line2D"] = Line2D
        with capture_output() as captured:
            exec(compile(cells[cell_id], cell_id, "exec"), namespace)
        print(f"Completed {cell_id}", flush=True)
        if captured.stderr:
            print(captured.stderr, file=sys.stderr, flush=True)
        if cell_id in ("si-timestep-localization-plot-code", "si-timestep-ae-plot-code"):
            stem = FIGURES[0] if "localization" in cell_id else FIGURES[1]
            report[stem] = [
                {
                    "dimer": dimer, "ylim": list(ax.get_ylim()),
                    "xticks": list(ax.get_xticks()),
                    "annotations": [text.get_text() for text in ax.texts],
                }
                for dimer, ax in zip(namespace["DIMERS"], namespace["fig"].axes)
            ]
    (WORK / "plot_checks.json").write_text(json.dumps(report, indent=2) + "\n")
    if args.publish:
        for stem in (() if args.ae_only else STEMS):
            shutil.copy2(ROOT / "Tables" / f"{stem}.tex", PAPER / "Tables" / f"{stem}.tex")
        for stem in (FIGURES[1:] if args.ae_only else FIGURES):
            for suffix in (".pdf", ".png", ".pgf"):
                shutil.copy2(ROOT / "Figures" / f"{stem}{suffix}", PAPER / "Figures" / f"{stem}{suffix}")
    if args.ae_only:
        subprocess.run(
            ["pdftoppm", "-png", "-scale-to", "1900",
             str(ROOT / "Figures" / f"{FIGURES[1]}.pdf"), str(WORK / FIGURES[1])],
            check=True, capture_output=True,
        )
        print("Redrew and rendered only the AE timestep figure.", flush=True)
        sys.exit(0)

# Embed the table text: the desktop compiler cannot resolve project \input files.
preamble = (PAPER / "si.tex").read_text().split(r"\begin{document}", 1)[0]
for number, stem in enumerate(STEMS, start=4):
    wrapper = WORK / f"{stem}_preview.tex"
    wrapper.write_text(
        preamble + "\n\\begin{document}\n\\pagestyle{empty}\n"
        + f"\\setcounter{{table}}{{{number}}}\n"
        + (ROOT / "Tables" / f"{stem}.tex").read_text()
        + "\n\\clearpage\n\\end{document}\n"
    )
    if args.prepare_only:
        print(f"Prepared {wrapper.name}", flush=True)
        continue
    for _ in range(2):
        result = subprocess.run(
            ["xelatex", "-interaction=nonstopmode", "-halt-on-error", "-no-shell-escape",
             f"-jobname={stem}", f"-output-directory={WORK}", str(wrapper)],
            cwd=WORK, capture_output=True, text=True,
        )
        if result.returncode:
            raise RuntimeError(result.stdout[-6000:])
    if args.publish:
        shutil.copy2(WORK / f"{stem}.pdf", PAPER / "Tables" / f"{stem}.pdf")
    print(f"Compiled {stem}.pdf", flush=True)

if not args.prepare_only:
    for stem in (*STEMS, *FIGURES):
        pdf = WORK / f"{stem}.pdf" if stem in STEMS else ROOT / "Figures" / f"{stem}.pdf"
        subprocess.run(
            ["pdftoppm", "-png", "-scale-to", "1900", str(pdf), str(WORK / stem)],
            check=True, capture_output=True,
        )
    print("Rendered four table PDFs and both revised timestep figures for visual checks.", flush=True)
