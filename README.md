# F-O field tight-gas petrophysics workflow

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24359456.svg)](https://doi.org/10.5281/zenodo.24359456)

Open-source Python workflow behind two companion papers on the F-O gas field, Bredasdorp Basin, offshore South Africa:

1. Amaechi, P.O., Afolayan, B.A., Opuwari, M. *Diagenetic controls on reservoir quality, permeability prediction and net pay in tight gas sandstones of the Bredasdorp Basin, offshore South Africa.*
2. Amaechi, P.O., Afolayan, B.A., Opuwari, M. *Saturation height modelling, formation-pressure screening and volumetric uncertainty in a tight, overpressured gas reservoir: F-O field, Bredasdorp Basin, offshore South Africa.*

**Both papers share this repository.** The primary results come from the archived Python models. Interactive Petrophysics 2026 supplied supplementary comparisons with separate settings. The repository does not include IP sessions or the restricted PASA well, core and pressure files. See [data access](data/README.md). Reproducing the calculations requires authorised inputs. Some figure labels and notebook commentary refer to earlier drafts.

## Guide to the two papers

- **Paper 1.** Notebooks 02–04 prepare the depth matches, porosity, permeability and saturation models. Notebook 06 covers the mineral model and rock typing. For Figure 3, notebook 03 plots one log sample per plug. Model scores use three-sample means. Local bias correction uses the target well's core and is separate from blind prediction.
- **Paper 2.** [Notebook 05](notebooks/05_pressure_capillary_shm_uncertainty.ipynb) includes formation pressures, the capillary-pressure fit, saturation–height modelling and Monte Carlo uncertainty. See also [pressure extraction](petrotools/pressure_extract.py), [height model](petrotools/shm.py) and [residual gas](scripts/residual_gas/resgas.py).
- **Joint sensitivity analysis, added in v1.1.0.** [The comparison script](scripts/permeability_sensitivity.py) compares PERM and PERM_RT for Paper 1 Table 6 and Paper 2 Table 4b. It uses the saved curves without retraining. Pay is calculated on matched samples at 0.1524 m spacing. Saturation comparisons use a separate gas-leg mask.

Run from the repository root with Python, pandas and NumPy:

```bash
python scripts/permeability_sensitivity.py /path/to/project
```

Supply the original private export layout under that directory. The script searches recursively under `IP*pack*/` for `capillary_pressure_for_IP.csv` and `IP_parameters_per_well.csv`, and under `F-O_com*/` for each `<well>_composite_v7.csv` (measured depth in metres first, PHIT, VSH_GR, SW, SW_WS_SCAL, PERM, PERM_RT). Use the datum-corrected v7 curves. The script overrides legacy F-O4 and F-R1 datum entries. It prints per-well summaries only. Keep all private inputs outside the public repository.

## Repository layout

| Folder | Content |
|---|---|
| `scripts/composite_build/` | Tape decoding (LIS/DLIS), splicing, log clean-up, core-report OCR parsing, core–log depth matching, pretest extraction from tapes, capillary-pressure assembly. Produces the well composites (v2–v3). Run `run_all.py` after setting the paths at the top of each script. |
| `notebooks/01_lis_dlis_parsing.ipynb` | Worked example of reading the legacy LIS tapes (F-O1). |
| `notebooks/02_…` to `07_…` | Core–log QC; shale volume, porosity and permeability; Rw, m\* calibration, saturation and net pay; pressures, J-function, saturation–height model and Monte Carlo; rock typing and mineral model; machine-learning permeability (Paper 3, in preparation). Edit the paths in Cell 1 only. |
| `petrotools/` | Library used by the notebooks: `saturation.py`, `petromodels.py`, `mineral.py`, `rocktype.py`, `shm.py` (datums, GWC), `pressure_extract.py`, `coretools.py`, `mlperm.py`, readers and QC plots. |
| `scripts/petrography/` | Figure 9 of Paper 1 (thin-section and modal data). |
| `scripts/residual_gas/` | Neutron–density residual-gas test (Paper 2, Section 5.1). |
| `scripts/figures/` | Paper figure scripts, including the QGIS location maps (Figure 1 of both papers; needs the georeferenced PetroSA depth map, which is not distributed) and the chronostratigraphic chart (Paper 1, Figure S1). |

## Running

```bash
pip install -r requirements.txt
# 1. place the PASA data as described in data/README.md
# 2. build the composites
python scripts/composite_build/run_all.py
# 3. run notebooks 02 to 07 in order (each writes the composite version used by the next)
```

Tested with Python 3.12, NumPy 2.5, SciPy 1.18, pandas 3.0, scikit-learn 1.9, Matplotlib 3.11, lasio 0.32 and dlisio 1.0.

Some scripts in `scripts/composite_build/` were written for a single working session and still use relative paths such as `work/` and `data/raw/`; set these to your own folders before running.

## Licence and citation

Code: MIT licence (see `LICENSE`). Please cite the papers above and this repository: Amaechi, P.O., Afolayan, B.A., Opuwari, M., 2026. *F-O field tight-gas petrophysics: open-source workflow*, all versions. Zenodo. https://doi.org/10.5281/zenodo.24359456 (see also `CITATION.cff`).
