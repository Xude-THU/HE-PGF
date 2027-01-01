# Hydrogen adsorption on doped graphene models

The archive contains optimized structures, signed DFT hydrogen adsorption free energies, clean-site descriptors and a reproducible regression and capacitance workflow. See the [CP2K guide](cp2k/README.md) for descriptor extraction and the single-point example. All energies used by the regression are in eV.

## Reproduce the results

Extract the entire archive. From this folder, using Python 3.12, run

```sh
python -m pip install -r requirements.txt
python run_all.py
```

Windows users with the dependencies installed can double-click run_all.bat. The calculation regenerates both results directories and then runs verify.py. No external data files are required. Close any CSVs open in Excel before running. To check the supplied results alone, run `python verify.py`. The SHA256SUMS.txt manifest covers the inputs, reference tables, documentation, structures and scripts. Regenerated outputs are checked numerically. For modified copies of the input tables, `python run_all.py --no-check` skips the final reference comparison. The scripts check the sample counts and schema of this specific study.

| Script relative to model/ | Main inputs | Output in the corresponding results folder |
|---|---|---|
| machine_learning/01_train.py | Training.xlsx | ridge.json, coefficients, grouped predictions, fold-specific features and scores |
| machine_learning/02_validate.py | ridge.json and Validation.xlsx | 27 predictions, overall and subgroup errors, two controls and paired DFT tables |
| prediction/03_predict.py | ridge.json and Prediction.xlsx | 2,026 signed predictions, extrapolation flags, violin data and summary statistics |
| prediction/04_capacitance.py | site_predictions.csv, Areas and DFT labels from both workbooks | two sets of capacitance curves, 0.80 eV summary and site contributions |

Each figure is available as a PDF and a 300 dpi PNG. The scripts use Python, NumPy, pandas, openpyxl and Matplotlib. The reference tables are used for post-run checks only.

## Structure and record identifiers

The indexed structures in the four folders comprise 28 small and 6 large clean slabs, and 211 small and 56 large H adsorption structures, respectively. The additional 448-carbon GF.vasp is a reference outside the indexed 301 structures and was excluded from training and screening. The two series are historical groupings. Some small cells contain defects, several elements or no dopant. POSCAR coordinates are in Å. The extra H is last in each adsorbed structure. Pre-existing H atoms can also be present.

In structure_index.csv, No identifies an included adsorption configuration. Site labels use the clean CP2K atom number, starting at one. Use the VASP_file path relative to structure/ to locate a file and atom_index.csv to convert between CP2K and element-grouped POSCAR numbers. Atom roles include site and H_ads. The two configurations at (C-B-O)1_C022 share a clean site and have individual file suffixes. Two excluded structures are preserved for provenance, one bridge site and one ambiguous terminal site after substantial oxygen displacement.

The 265 included configurations comprise 236 training observations (209 small, 6 LE, 11 ME, 10 HE), 27 test sites (5 ME, 4 HE and 18 derivatives), and 2 HE controls (C096 and C106) known when the paired sites were chosen. The controls contribute to the DFT comparisons and coverage analysis only. The 8-site ME/HE comparison overlaps with the 24 matched HE-series configurations. Their union consists of 29 sites.

## DFT energy references

The reference directory under machine_learning contains CP2K_single_points.csv, with electronic energy terms and output hashes, and DFT_energies.csv, with the energy balance and archived label for every configuration. File identifiers include batch names to distinguish repeated filenames. The 305 output records include separate references across batches. For three fluorinated entries ending in H2 in the historical structure IDs, the corresponding output names in the F (1) batch end in H. Assignments were checked against the archived energies.

```text
E0 = E_total − 0.5 E_electronic_entropic                       [Ha]
ΔE = (E0(slab + H) − E0(slab) − E0(H₂)/2) × 27.211386245988   [eV]
ΔG_H* = ΔE + 0.24                                             [eV]
```

The maximum absolute difference from the archived labels was below 0.000004 eV. The frozen labels are retained. The workbook descriptors are the starting point for the ML workflow. Full CP2K logs, wavefunctions, density grids and the electronic-structure preprocessing environment are outside this archive.

## Regression and validation

Training.xlsx contains the 31 retained descriptors in Train and 27 additional candidates in Additional. The Descriptors sheet records units, definitions and selection order. Each input describes the relaxed clean slab at the site corresponding to the final adsorption center. Adsorbed H coordinates and energies are excluded from the feature set.

The original screening used 226 records before ten HE records were added. Descriptors had to vary within at least two training substrates. A within-substrate ridge fit ranked terms by absolute standardized coefficient. Terms below 0.020 eV or with an absolute Pearson correlation of at least 0.98 with a previously retained term were discarded. The fixed 31-term list was refitted on 236 observations from 31 substrates. Two observations at one site each receive half weight, yielding 235 distinct sites.

Features are standardized using site-weighted training means and population standard deviations. Within each substrate, the weighted means of the standardized predictors and target are removed for slope fitting. Each substrate receives the same total slope weight, and weights are rescaled to sum to the effective site count. Ridge regression uses α = 100. The intercept is the site-weighted mean of the uncentered training residuals before adding the intercept. The resulting prediction is the intercept plus the dot product of standardized features and coefficients. No target-slab energies are required at inference.

For grouped validation, each held-out substrate is predicted after independent screening and refitting on the remaining substrates. These 236 out-of-fold predictions give MAE 0.398 eV and R² 0.580. For the selected 27 test sites, MAE is 0.165 eV, RMSE is 0.227 eV and R² is 0.790. Some other ME and HE sites occur in training. These selected-site results should not be generalized to arbitrary unseen substrates. Errors are prediction minus signed DFT energy. Model summaries report signed means, which can include cancellation.

The reference files model_comparison.csv and comparison_oof.csv contain previously obtained grouped validation results for nine procedures. The column original refers to the frozen screening and regression procedure. The other methods were assessed retrospectively using four inner substrate-grouped folds for tuning. Only the frozen procedure is retrained by the included workflow.

## Screening and mean adsorption pseudocapacitance

The site populations are ME (414), HE (403), HE-noB (403), HE-noF (403) and HE-noBF (403). Eligible terminal oxygen atoms bonded to heteroatoms are included. Lattice oxygen is excluded. Distribution summaries use all predicted signed free energies, including sites present in training. Outside_terms lists single-feature range violations. Predictions are neither clipped nor removed.

For independent, single-occupancy adsorption centers at 300 K, a positive shift x in hydrogen chemical potential favors adsorption. Each site is counted once and each adsorbed H transfers one electron. The zero-shift occupancy is subtracted.

```text
θᵢ(x) = 1 / (1 + exp[(ΔGᵢ − x)/(kBT)])
C̄_H(x) = 10⁶ e Σᵢ [θᵢ(x) − θᵢ(0)] / (2 A × 10⁻¹⁶ ΔV)    [µF cm⁻²]
```

Here kB = 8.617333262145 × 10⁻⁵ eV K⁻¹, e = 1.602176634 × 10⁻¹⁹ C and A = |a × b| is the one-face projected cell area in Å². Both faces enter the area normalization. For a one-electron process, the voltage interval ΔV in volts equals the numerical shift x in eV. The calculated quantity is an interval average from zero to x, with x in 0.01 eV steps through 1.23 eV. No direct conversion to a specific experimental reference electrode is assumed.

CH_DFT_first uses 50 available DFT energies and predictions for 1,976 other sites. CH_ML_only uses model predictions throughout. At 0.80 eV, the corresponding mean capacitances in the system order above are 92.85, 153.06, 121.64, 140.70, 109.42 and 97.20, 151.94, 123.30, 140.98, 110.49 µF cm⁻², respectively. These estimates cover the H adsorption contribution alone.
