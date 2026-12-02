# Pseudopotential localization errors in diffusion quantum Monte Carlo atomization energies

This repository contains the [calculation data](Data/README.md) and
[analysis notebook](analyse.ipynb) for the study of 12 diatomic molecules.

## Reproduce the figures and tables

Install Conda and XeLaTeX, with Fira Sans and Fira Math available to XeLaTeX.

```bash
git clone https://github.com/benshi97/Data_Localization.git
cd Data_Localization
conda env create -f environment.yml
conda activate skzcam
jupyter lab analyse.ipynb
```

In JupyterLab, select **Run → Run All Cells**. The notebook reads the bundled
calculation outputs and saves the figures to [Figures](Figures/) and the LaTeX
tables to [Tables](Tables/).

## Google Colab

[Open the notebook in Colab](https://colab.research.google.com/github/benshi97/Data_Localization/blob/main/analyse.ipynb)
and select **Runtime → Run all**. The notebook downloads the data and saves
figures and tables under `Data_Localization` in the runtime.
