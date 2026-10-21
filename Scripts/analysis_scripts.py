"""Numerical and LaTeX table helpers for the localization analysis."""

from collections.abc import Mapping

import numpy as np
import pandas as pd


HARTREE_TO_EV = 27.211386245988
HARTREE_TO_KCAL_MOL = 627.5094740631
HARTREE_TO_KJ_MOL = 2625.4996394799


def atomization_energy(
    molecule_energy: float,
    atomic_energies: Mapping[str, float],
    stoichiometry: Mapping[str, int],
) -> float:
    """Return ``sum(n_i E_i) - E_molecule`` in the input energy unit.

    With conventional negative electronic total energies, this definition gives
    a positive atomization energy for a bound molecule.
    """
    missing = set(stoichiometry).difference(atomic_energies)
    if missing:
        names = ", ".join(sorted(missing))
        raise KeyError(f"Missing atomic energies for: {names}")

    atomic_limit = sum(
        stoichiometry[element] * atomic_energies[element]
        for element in stoichiometry
    )
    return float(atomic_limit - molecule_energy)


def combine_independent_uncertainties(*uncertainties: float) -> float:
    """Combine independent one-standard-error uncertainties in quadrature."""
    values = np.asarray(uncertainties, dtype=float)
    if np.any(values < 0):
        raise ValueError("Uncertainties must be non-negative.")
    return float(np.sqrt(np.sum(values**2)))


def localization_error(approximation, reference):
    """Return approximation minus reference as a NumPy array."""
    return np.asarray(approximation, dtype=float) - np.asarray(reference, dtype=float)


def summary_statistics(errors) -> dict[str, float | int]:
    """Summarize finite signed errors with common benchmark statistics."""
    values = np.asarray(errors, dtype=float).ravel()
    values = values[np.isfinite(values)]
    if values.size == 0:
        raise ValueError("At least one finite error is required.")

    return {
        "n": int(values.size),
        "mean_error": float(np.mean(values)),
        "mean_absolute_error": float(np.mean(np.abs(values))),
        "root_mean_square_error": float(np.sqrt(np.mean(values**2))),
        "maximum_absolute_error": float(np.max(np.abs(values))),
    }


# Copied from Data_LNOMBECC/Scripts/analysis_scripts.py.
def convert_df_to_latex_input(
    df,
    start_input = '\\begin{table}\n',
    end_input = '\n\\end{table}',
    label = "tab:default",
    caption = "This is a table",
    replace_input = {},
    df_latex_skip = 0,
    adjustbox = 0,
    scalebox = False,
    multiindex_sep = "",
    filename = "./table.tex",
    index = True,
    column_format = None,
    center = False,
    rotate_column_header = False,
    output_str = False,
    float_fmt = None
):
    if column_format is None:
        column_format = "l" + "r" * len(df.columns)

    if label != "":
        label_input = r"\label{" + label + r"}"
    else:
        label_input = ""
    caption_input = r"\caption{" + label_input + caption +  "}"

    if rotate_column_header:
        df.columns = [r'\rotatebox{90}{' + col + '}' for col in df.columns]

    with pd.option_context("max_colwidth", 1000):
        if float_fmt is not None:
            df_latex_input = df.to_latex(escape=False, column_format=column_format,multicolumn_format='c', multicolumn=True,index=index,float_format=float_fmt)
        else:
            df_latex_input = df.to_latex(escape=False, column_format=column_format,multicolumn_format='c', multicolumn=True,index=index)
    for key in replace_input:
        df_latex_input = df_latex_input.replace(key, replace_input[key])

    df_latex_input_lines = df_latex_input.splitlines()[df_latex_skip:]
    # Get index of line with midrule
    toprule_index = [i for i, line in enumerate(df_latex_input_lines) if "toprule" in line][0]
    df_latex_input_lines[toprule_index+1] = df_latex_input_lines[toprule_index+1] + ' ' + multiindex_sep
    df_latex_input = '\n'.join(df_latex_input_lines)
    end_adjustbox = False

    if output_str:
        latex_string = ""
        latex_string += start_input + "\n"
        latex_string += caption_input + "\n"
        if center == True and adjustbox == 0:
            latex_string += r"\begin{adjustbox}{center}" + "\n"
            end_adjustbox = True
        elif adjustbox > 0 and center == False:
            latex_string += r"\begin{adjustbox}{max width=" + f"{adjustbox}" + r"\textwidth}" + "\n"
            end_adjustbox = True
        elif adjustbox > 0 and center == True:
            latex_string += r"\begin{adjustbox}{center,max width=" + f"{adjustbox}" + r"\textwidth}" + "\n"
            end_adjustbox = True
        if scalebox:
            latex_string += r"\begin{adjustbox}{scale=" + f"{scalebox}" + "}" + "\n"
            end_adjustbox = True
        latex_string += df_latex_input
        if end_adjustbox:
            latex_string += "\n\\end{adjustbox}"
        latex_string += "\n" + end_input
        return latex_string

    else:
        with open(filename, "w") as f:
            f.write(start_input + "\n")
            f.write(caption_input + "\n")
            if center == True and adjustbox == 0:
                f.write(r"\begin{adjustbox}{center}" + "\n")
                end_adjustbox = True
            elif adjustbox > 0 and center == False:
                f.write(r"\begin{adjustbox}{max width=" + f"{adjustbox}" + r"\textwidth}" + "\n")
                end_adjustbox = True
            elif adjustbox > 0 and center == True:
                f.write(r"\begin{adjustbox}{center,max width=" + f"{adjustbox}" + r"\textwidth}" + "\n")
                end_adjustbox = True
            if scalebox:
                f.write(r"\begin{adjustbox}{scale=" + f"{scalebox}" + "}" + "\n")
                end_adjustbox = True
            f.write(df_latex_input)
            if end_adjustbox:
                f.write("\n\\end{adjustbox}")
            f.write("\n" + end_input)
