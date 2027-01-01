"""Shared data checks, file handling and plots for the PGF hydrogen study."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt

HERE = Path(__file__).resolve().parent
PRED = HERE.parent / "prediction"
RESULT = HERE / "results"
SCREEN = PRED / "results"
SYSTEMS = ["ME_PGF", "HE_PGF", "HE_PGF_noB", "HE_PGF_noF", "HE_PGF_noBF"]
LABEL = dict(zip(SYSTEMS, ["ME-PGF", "HE-PGF", "HE-noB", "HE-noF", "HE-noBF"]))
COLORS = dict(zip(SYSTEMS, ["#284EC3", "#D72E3E", "#008B69", "#9247C7", "#435466"]))
ENERGY = r"$\Delta G_{\mathrm{H}^*}$"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10, "pdf.fonttype": 42,
                     "axes.spines.top": False, "axes.spines.right": False,
                     "axes.labelsize": 11, "legend.frameon": False, "axes.axisbelow": True})


def read_table(path, sheet, count, key="No"):
    frame = pd.read_excel(path, sheet_name=sheet, engine="openpyxl", keep_default_na=False)
    if len(frame) != count or frame[key].duplicated().any() or frame[key].eq("").any():
        raise ValueError(f"{path.name} / {sheet}: expected {count} unique {key} entries")
    if "Atom_ID" in frame:
        expected = (frame.Model + "_" + frame.Element +
                    frame.Atom_ID.astype(int).astype(str).str.zfill(3))
        if not frame.Site.eq(expected).all():
            raise ValueError(f"{sheet}: site ID does not match the substrate and atom ID")
    return frame


def numbers(frame, columns):
    data = frame[columns].to_numpy(dtype=float)
    if not np.isfinite(data).all():
        raise ValueError("Missing or non-finite numeric input")
    return data


def write_csv(frame, path):
    path.parent.mkdir(exist_ok=True, parents=True)
    frame.to_csv(path, index=False, encoding="utf-8-sig", float_format="%.15g")


def load_model():
    return json.loads((RESULT / "ridge.json").read_text(encoding="utf-8"))


def predict(frame, model):
    x = numbers(frame, model["features"])
    z = (x - model["mean"]) / model["scale"]
    return z @ model["standardized_coefficient_eV"] + model["intercept_eV"]


def metrics(frame, group):
    observed = numbers(frame, "DFT_eV")
    delta = numbers(frame, "Prediction_eV") - observed
    total = np.sum((observed - observed.mean()) ** 2)
    return {"Group": group, "N": len(frame), "MAE_eV": np.abs(delta).mean(),
            "RMSE_eV": np.sqrt(np.mean(delta**2)), "Bias_eV": delta.mean(),
            "R2": 1 - np.sum(delta**2) / total if total > 0 else np.nan}


def export_figure(fig, base):
    for suffix in [".pdf", ".png"]:
        fig.savefig(base.with_suffix(suffix), dpi=300, facecolor="white",
                    bbox_inches="tight", pad_inches=0.15)
    plt.close(fig)


def parity(frame, name, out, by_model=False):
    stats = metrics(frame, name)
    fig, ax = plt.subplots(figsize=(5.1, 4.6), layout="constrained")
    x, y = frame.DFT_eV, frame.Prediction_eV
    bounds = [min(x.min(), y.min()), max(x.max(), y.max())]
    pad = 0.08 * (bounds[1] - bounds[0])
    limits = (bounds[0] - pad, bounds[1] + pad)
    ax.plot(limits, limits, "--", color="#7A8490", lw=1.1, zorder=1)
    if by_model:
        for model, marker in zip(SYSTEMS, ["o", "s", "^", "D", "v"]):
            rows = frame[frame.Model == model]
            ax.scatter(rows.DFT_eV, rows.Prediction_eV, s=46, marker=marker,
                       edgecolor="white", linewidths=.5, color=COLORS[model], label=LABEL[model])
        ax.legend(loc="center left", bbox_to_anchor=(1.01, .5), fontsize=9)
    else:
        ax.scatter(x, y, s=25, edgecolor="white", linewidth=.3, color="#287788", alpha=.8)
    ax.set(xlim=limits, ylim=limits, aspect="equal", xlabel="DFT " + ENERGY + " (eV)",
           ylabel=("Prediction" if by_model else "Cross-validated prediction") + " (eV)")
    ax.set_title(name, loc="left", fontweight="bold", pad=24)
    ax.text(0, 1.02, f"n = {len(x)}     MAE = {stats['MAE_eV']:.3f} eV     "
            f"$R^2$ = {stats['R2']:.3f}", transform=ax.transAxes, fontsize=9)
    export_figure(fig, out)
