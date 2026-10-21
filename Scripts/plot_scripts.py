"""Shared Matplotlib style configuration for the analysis notebook."""

import shutil

import matplotlib as mpl


COLOR_CYCLE = ["#4363d8", "#e6194b", "#3cb44b", "#f58231", "#911eb4"]

PLOT_STYLE = {
    "axes.prop_cycle": mpl.cycler(color=COLOR_CYCLE),
    "figure.dpi": 120,
    "font.family": "sans-serif",
    "font.size": 9,
    "axes.labelsize": 9,
    "axes.titlesize": 10,
    "legend.fontsize": 8,
    "xtick.labelsize": 8,
    "ytick.labelsize": 8,
    "axes.linewidth": 0.8,
    "savefig.bbox": "tight",
}

PGF_STYLE = {
    "text.usetex": True,
    "pgf.texsystem": "xelatex",
    "pgf.rcfonts": False,
    "pgf.preamble": "\n".join(
        [
            r"\usepackage{amsmath}",
            r"\usepackage{amssymb}",
            r"\usepackage[mathrm=sym]{unicode-math}",
            r"\setmainfont[BoldFont={FiraSans-SemiBold.otf},ItalicFont={FiraSans-Italic.otf},BoldItalicFont={FiraSans-SemiBoldItalic.otf}]{FiraSans-Regular.otf}",
            r"\setsansfont[BoldFont={FiraSans-SemiBold.otf},ItalicFont={FiraSans-Italic.otf},BoldItalicFont={FiraSans-SemiBoldItalic.otf}]{FiraSans-Regular.otf}",
            r"\setmathfont{FiraMath-Regular.otf}",
        ]
    ),
}


def textrue_import() -> None:
    """Use the PGF backend with XeLaTeX, Fira Sans, and Fira Math."""
    if shutil.which("xelatex") is None:
        raise RuntimeError("XeLaTeX is required for the publication plot style.")

    mpl.use("pgf")
    mpl.rcParams.update(PLOT_STYLE | PGF_STYLE)


def texfalse_import() -> None:
    """Use the matching Matplotlib style without a LaTeX installation."""
    mpl.rcParams.update(PLOT_STYLE | {"text.usetex": False})
