"""Mean H adsorption capacitance from signed, site-resolved adsorption free energies."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "machine_learning"))
from pgf import (HERE, PRED, SCREEN, SYSTEMS, LABEL, COLORS, read_table,
                 write_csv, export_figure, plt)

T = 300.0  # K
KB = 8.617333262145e-5  # eV / K
E_CHARGE = 1.602176634e-19  # C
SHIFTS = np.arange(1, 124) / 100.0  # eV, positive shift favors H uptake
REFERENCE = 0.80


def occupancy(energy, shift):
    """Numerically stable logistic function. Inputs are in eV."""
    return np.exp(-np.logaddexp(0.0, (energy - shift) / (KB*T)))


def calculate(energy, area):
    # Single-H, independent sites. One electron per H. Count each center once.
    initial = occupancy(energy, 0.)
    final = occupancy(energy[None, :], SHIFTS[:, None])
    delta = final - initial
    # Area is the one-face projection in Angstrom^2. Convert both faces to cm^2.
    # For one electron the numerical voltage span in V equals the shift in eV.
    area_cm2 = 2 * area * 1.e-16
    factor = E_CHARGE * 1.e6 / (area_cm2 * SHIFTS)
    cap = delta.sum(axis=1) * factor
    ref = np.flatnonzero(np.isclose(SHIFTS, REFERENCE))[0]
    return cap, initial, final[ref], delta[ref] * factor[ref]


def plot_curves(curves, name, title):
    fig, ax = plt.subplots(figsize=(6.9, 4.4), layout="constrained")
    for model in SYSTEMS:
        ax.plot(SHIFTS, curves[model], lw=2, color=COLORS[model], label=LABEL[model])
        y = np.interp(REFERENCE, SHIFTS, curves[model])
        ax.scatter(REFERENCE, y, s=24, color=COLORS[model], edgecolor="white", lw=.6, zorder=3)
    ax.axvline(REFERENCE, color="#8D9CA6", lw=1, linestyle="--", zorder=1)
    ax.set(xlim=(0,1.24), xlabel=r"Hydrogen chemical potential shift $\Delta\mu_{\mathrm{H}}$ (eV)",
           ylabel=r"Mean $C_{\mathrm{H}}$ ($\mu$F cm$^{-2}$)")
    ax.set_ylim(bottom=0)
    ax.grid(axis="y", color="#ECF0F3")
    ax.legend(loc="center left", bbox_to_anchor=(1.01,.5))
    ax.set_title(title, loc="left", fontweight="bold", pad=12)
    export_figure(fig, SCREEN / name)


def main():
    predictions = pd.read_csv(SCREEN / "site_predictions.csv", encoding="utf-8-sig")
    areas = read_table(PRED / "Prediction.xlsx", "Areas", 5, "Model").set_index("Model")
    labels = []
    for filename, sheet, n in [("Training", "Train", 236), ("Validation", "Test", 27),
                               ("Validation", "Known", 2)]:
        table = read_table(HERE / (filename+".xlsx"), sheet, n)
        subset = table.loc[table.Model.isin(SYSTEMS), ["Site","DFT_eV"]].copy()
        subset["DFT_set"] = sheet
        labels.append(subset)
    measured = pd.concat(labels, ignore_index=True)
    if len(measured) != 50 or not set(measured.Site).issubset(predictions.Site):
        raise ValueError("Check DFT IDs against the screening inputs")
    data = predictions[["Model","Site","Prediction_eV"]].merge(
        measured, on="Site", how="left", validate="one_to_one")
    data["Source"] = np.where(data.DFT_set.isna(), "ML", "DFT")
    data["Used_eV"] = data.DFT_eV.fillna(data.Prediction_eV)
    if not np.isfinite(data[["Prediction_eV","Used_eV"]].to_numpy()).all():
        raise ValueError("Invalid energy")
    curves = {"Delta_mu_H_eV": SHIFTS}
    ml = {"Delta_mu_H_eV": SHIFTS}
    contributions, stats = [], []
    for model in SYSTEMS:
        frame = data.loc[data.Model == model].copy()
        area = float(areas.at[model,"Area_one_face_A2"])
        n_dft = int(frame.DFT_eV.count())
        if not np.isfinite(area) or area <= 0 or len(frame) != areas.at[model,"Sites"]:
            raise ValueError(f"Check the area and number of sites for {model}")
        if n_dft != (16 if model in SYSTEMS[:2] else 6):
            raise ValueError(f"Check DFT coverage for {model}")
        main_curve, start, end, parts = calculate(frame.Used_eV.to_numpy(), area)
        ml_curve, _, _, pure_parts = calculate(frame.Prediction_eV.to_numpy(), area)
        curves[model], ml[model] = main_curve, ml_curve
        frame["Theta_0"] = start
        frame["Theta_080"] = end
        frame["Delta_theta"] = end-start
        frame["CH_080_uF_cm2"] = parts
        frame["ML_only_CH_080_uF_cm2"] = pure_parts
        contributions.append(frame)
        stats.append(dict(Model=model, N=len(frame), N_DFT=n_dft, Area_one_face_A2=area,
                          Delta_N=(end-start).sum(), CH_DFT_first_uF_cm2=parts.sum(),
                          CH_ML_only_uF_cm2=pure_parts.sum()))
    summary = pd.DataFrame(stats)
    write_csv(pd.DataFrame(curves), SCREEN / "CH_DFT_first.csv")
    write_csv(pd.DataFrame(ml), SCREEN / "CH_ML_only.csv")
    write_csv(pd.concat(contributions), SCREEN / "site_contributions_080.csv")
    write_csv(summary, SCREEN / "CH_080.csv")
    plot_curves(curves, "CH_DFT_first", "H adsorption with available DFT energies")
    plot_curves(ml, "CH_ML_only", "H adsorption from model predictions")
    print("Mean C_H at 0.80 eV, in microfarads per square centimeter")
    print(summary.round(5).to_string(index=False))


if __name__ == "__main__":
    main()
