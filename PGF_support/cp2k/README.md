# CP2K calculations and site descriptors

The scripts reproduce 58 candidate descriptors for 3,657 atoms on 34 clean substrates. The regression uses 31 of these descriptors. Relaxed H adsorption structures identify the adsorption centers. All model inputs describe those centers on the clean substrates.

## Reproduce the archived descriptors

Extract the repository and run the following commands from the `PGF_support/cp2k` directory using Python 3.12.

```sh
python -m pip install -r requirements.txt
python extract.py --check
```

Windows users can also double-click `run_descriptors.bat` after installing the dependencies. This workflow uses the supplied charge data and spectral intermediates. Only the final comparison reads the reference workbooks. It checks site identifiers, column order and 77,393 descriptor values with an absolute tolerance of 10⁻⁸.

For a standalone copy of this folder, use `python extract.py`. If the workbooks are stored elsewhere, run `python compare.py --model "path/to/PGF_support/model"`. The scripts write CSV files to [results](results/) and leave the Excel workbooks unchanged.

| Output | Contents |
|---|---|
| [Train.csv](results/Train.csv) | 236 training records and 31 model descriptors |
| [Additional.csv](results/Additional.csv) | 27 additional candidate descriptors for the same 236 records |
| [Test.csv](results/Test.csv) | 27 withheld sites and 31 model descriptors |
| [Known.csv](results/Known.csv) | Two previously known HE controls, excluded from test scores |
| [Sites.csv](results/Sites.csv) | 2,026 screening sites and 31 model descriptors |
| [Areas.csv](results/Areas.csv) | Projected cell areas and candidate counts for five systems |
| [all_atoms.csv](results/all_atoms.csv) | All 58 descriptors and the candidate flag for each clean atom |
| [image_map.csv](results/image_map.csv) | Supercell atom numbers, parent atoms and lattice translations |
| [spectral_checks.csv](results/spectral_checks.csv) | Fermi levels, orbital counts, wavefunction checksums and Multiwfn comparisons |
| [comparison.csv](results/comparison.csv) | Columnwise discrepancies from the three workbooks |

Use `No` and `Site` together to identify an adsorption configuration. The two configurations at `(C-B-O)1_C022` share a clean site and retain separate records. The signed target `DFT_eV` is stored in the model workbooks. See the [descriptor dictionary](descriptors.csv) for definitions, units and selection order.

## Single-point energy calculation

[single_point.inp](single_point.inp) is the original `HEC_H_C60.inp` for site `HE_PGF_C060` with comments and blank lines removed. It uses revPBE-D3(BJ), XY periodicity, the Γ point, charge 0 and multiplicity 2. CP2K requires the data files `BASIS_MOLOPT_UZH`, `POTENTIAL_UZH` and `dftd3.dat`.

For another system, update `PROJECT`, `CELL` and `COORD` and check `CHARGE` and `MULTIPLICITY` against the intended electronic state. The 28 small cells used a 5 × 5 × 1 Monkhorst–Pack mesh for the energy calculations. Use consistent settings for each clean slab and its adsorbed counterpart.

```sh
python read_energy.py clean.out slab_H.out H2.out
```

The script reads the converged slab energies and the H₂ reference. It also accepts the final H₂ energy from a completed geometry optimization. The archived convention is

```text
E₀ = E_total − 0.5 E_electronic_entropic                          [Ha]
ΔG_H* = 27.211386245988 × [E₀(slab + H) − E₀(slab) − E₀(H₂)/2] + 0.24 [eV]
```

For `HE_PGF_C060`, this gives −0.1122156588 eV.

## Clean-substrate calculations

The adsorption energy template does not generate all electronic descriptors. Separate PBE calculations supplied the following data.

| Calculation | Settings | Required output |
|---|---|---|
| Charges and spin | XYZ periodicity with a dipole correction along Z. Small cells used a 5 × 5 × 1 mesh and a 30 Å cell height. Large cells used the Γ point and a 40 Å cell height. | CP2K output with Mulliken and Hirshfeld tables. Periodic REPEAT charges from RESP with `USE_REPEAT_METHOD T` and spherical sampling, in .resp or converted .chg format. |
| Orbital projections | XY periodicity and the Γ point. Small cells used 4 × 4 in-plane supercells with a height of 15 Å. Large cells used 1 × 1 cells with a height of 30 Å. | CP2K output containing the Fermi energies, orbital counts and electron counts for both spins, plus the `MO_MOLDEN` wavefunction file with `NDIGITS 9`. |

[cells.csv](cells.csv) and [coordinates.csv.gz](coordinates.csv.gz) preserve the cell vectors and CP2K atom order. [samples.csv](samples.csv) maps adsorption records to clean sites. [systems.csv](systems.csv) relates the published model names to the source file identifiers.

## Recompute projections from raw data

The original Molden files and Multiwfn executable are external to this repository. The menu sequence was tested with Multiwfn 2026.12.3. Process one system at a time to limit memory use.

1. In `raw/pdos`, place the wavefunction calculation log and Molden file for each system. Use the `pdos` column of systems.csv as the prefix for `.out` and `-MOS-1_0.molden`.
2. In `raw/charge`, place one population log and one net-charge file for each system. Use the `Base` column with `.out` and either `.chg` or `.resp`. The loader also recognizes the original WF and RESP suffixes and the HEC5 prefix.
3. Run the extraction. Omit `--multiwfn` if the executable is on PATH.

```sh
python extract.py --raw raw --multiwfn "path/to/Multiwfn" --check
```

For the original directory layout, use `python extract.py --archive PBED_DIR HEC_DIR LARGE_DIR --check`. Replace the three directory arguments with the actual paths. The small-cell charge data are under `HEC_DIR/charge fluctuation` in directories beginning with `hirshfeld` and `repeat`. The loader accepts localized directory suffixes. The derivative logs are in `PBED_DIR/qiaochu`.

The full workflow writes per-image moments to `work/spectral`. After an interruption, add `--resume` only if the inputs are unchanged. To reuse those moments with the bundled charge data, run `python extract.py --spectral work/spectral`.

For one system, run `python spectra.py --pbed PBED_DIR --only HE_PGF`. By default, Multiwfn independently checks the total and p-projected DOS and the total and global pz projections of one reference atom in each system. The reported discrepancy is the maximum absolute difference divided by the reference peak height. For existing spin-resolved Multiwfn exports, `spectra.py --exported` checks the total and p-projected curves. The `--skip-multiwfn` option runs only the Python projection. If the Multiwfn menu changes, check the input sequence in `check_multiwfn` in [spectra.py](spectra.py).

## Descriptor definitions and scope

- **Local geometry and charges.** [local_features.py](local_features.py) checks element order, coordinates and cell dimensions. The bond criterion is 0.30 Å < d ≤ 1.20(rᵢ + rⱼ), where d is the minimum periodic distance. Element proximity is exp[−d/(2 Å)] for the nearest other atom of that element and zero if absent. Site height is the absolute displacement from the median carbon z coordinate. Charge statistics use bonded neighbors and population standard deviations.
- **Orbital projections.** For each molecular orbital, SCPA normalizes squared basis-function coefficients by their sum. The script accumulates the atomic total, p and global pz contributions, shifts each spin channel by its Fermi energy and applies Gaussian broadening with a full width at half maximum of 0.5 eV. Integrated spectral weights use differences of Gaussian cumulative probabilities. The factor of 0.1 used for the Multiwfn reference plots is excluded from the descriptors.
- **Equivalent images.** The [spectral intermediates](intermediate/spectral/) store the intensity at the Fermi level, four window integrals and the occupied moments M₀ and M₁ per channel and image. [extract.py](extract.py) calculates M₁/M₀ for each image before averaging the 16 equivalent values in the small-cell series. The [charge intermediates](intermediate/charge/) contain the relevant CP2K log sections and REPEAT values.
- **Screening sites.** Eligible elements are C, B, N, O and S. Centers already bonded to H are excluded. Oxygen is eligible only when all its bonded neighbors are dopants. LE-PGF contributes to training and the atomic archive but is omitted from the five screening distributions.

The workflow assumes the supplied structures, atom maps and Molden basis layout. New structures or basis sets require corresponding updates to the geometry tables, orbital shell definitions and site maps.
