"""Post-run checks. Reference data are used only after training and prediction, never for fitting."""
from pathlib import Path
import hashlib
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
ML = ROOT / "model/machine_learning"
REF = ML / "reference"
PRE = ROOT / "model/prediction/results"


def read(path):
    return pd.read_csv(path, encoding="utf-8-sig", float_precision="round_trip")


def check_dft():
    log = read(REF / "CP2K_single_points.csv").set_index("File", verify_integrity=True)
    rows = read(REF / "DFT_energies.csv")
    if len(rows) != 267 or len(log) != 305 or not log.SCF_normal.all():
        raise ValueError("Incomplete single-point reference")
    corrected = log.Total_Ha - .5 * log.Electronic_entropic_Ha
    np.testing.assert_allclose(corrected, log.E0_Ha, rtol=0, atol=1.e-10)
    dg = (rows.Ads_log.map(corrected) - rows.Slab_log.map(corrected)
          - .5*rows.H2_log.map(corrected))*27.211386245988 + .24
    np.testing.assert_allclose(dg, rows.Archived_DG_eV, atol=4.e-6, rtol=0)
    idx = read(ROOT / "structure/structure_index.csv").set_index("path", verify_integrity=True)
    if len(idx) != 301 or not all((ROOT / "structure" / p).is_file() for p in idx.index):
        raise ValueError("Incomplete geometry archive")
    np.testing.assert_allclose(rows.VASP_file.map(idx.DG_eV), rows.Archived_DG_eV, atol=1.e-9, rtol=0)
    print(f"301 structures. 267 DFT energies, max |difference| = {abs(dg-rows.Archived_DG_eV).max():.3g} eV.")


def check_results():
    cv = read(ML / "results/grouped_cv.csv").set_index("No")
    comparison = read(REF / "comparison_oof.csv").set_index("No")
    np.testing.assert_allclose(cv.Prediction_eV, comparison.original.loc[cv.index], atol=1.e-7, rtol=0)
    scores = read(ML / "results/test_scores.csv").set_index("Group")
    np.testing.assert_allclose(scores.loc["All test sites", ["N","MAE_eV","RMSE_eV","R2"]],
                               [27,.16486695135,.22712229467,.7900864881], rtol=0, atol=1.e-7)
    systems = ["ME_PGF","HE_PGF","HE_PGF_noB","HE_PGF_noF","HE_PGF_noBF"]
    summary = read(PRE / "distribution_summary.csv").set_index("Model").loc[systems]
    np.testing.assert_array_equal(summary.N, [414,403,403,403,403])
    np.testing.assert_allclose(summary.Mean_eV, [.859926670,.682339255,.781172715,.736552279,.830617500],
                               atol=1.e-7, rtol=0)
    expected = {"CH_DFT_first": [92.846765,153.061482,121.644514,140.698677,109.416288],
                "CH_ML_only": [97.201091,151.941710,123.302069,140.982433,110.486111]}
    for name, reference in expected.items():
        curve = read(PRE / (name + ".csv")).set_index("Delta_mu_H_eV")
        np.testing.assert_allclose(curve.index, np.arange(1,124)/100., rtol=0, atol=1.e-10)
        np.testing.assert_allclose(curve.loc[.80,systems], reference, rtol=0, atol=1.e-5)
    print("Grouped validation, 27-site scores, five distributions and 0.80 eV capacitances agree.")


def check_files():
    errors = []
    for line in (ROOT / "SHA256SUMS.txt").read_text(encoding="utf8").splitlines():
        digest, filename = line.split("  ",1)
        path = ROOT / filename
        if not path.is_file() or hashlib.sha256(path.read_bytes()).hexdigest() != digest:
            errors.append(filename)
    if errors:
        raise ValueError("Files changed since packaging: " + ", ".join(errors))
    print("File checksums agree for the inputs, scripts and reference data.")


if __name__ == "__main__":
    check_dft()
    check_results()
    check_files()
    print("PASS")
