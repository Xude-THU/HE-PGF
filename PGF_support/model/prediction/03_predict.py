"""Predict signed Delta G at each clean site and summarize the five distributions."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "machine_learning"))
from pgf import (PRED, SCREEN, SYSTEMS, COLORS, LABEL, ENERGY, load_model,
                 read_table, numbers, predict, write_csv, export_figure, plt)


def distribution_plot(groups, means):
    fig, ax = plt.subplots(figsize=(7.3, 4.5), layout="constrained")
    pos = np.arange(1, 6)
    artists = ax.violinplot(groups, positions=pos, widths=.82, points=250,
                            showextrema=False, bw_method="scott")
    for model, body in zip(SYSTEMS, artists["bodies"]):
        body.set_facecolor(COLORS[model])
        body.set_edgecolor(COLORS[model])
        body.set_alpha(.65)
        body.set_linewidth(1.3)
    ax.hlines(means, pos-.17, pos+.17, lw=2, color="#132C3F", label="Mean")
    ax.axhline(0, color="#8495A3", lw=1, ls="--")
    ax.set_xticks(pos, [f"{LABEL[s]}\nn = {len(g)}" for s,g in zip(SYSTEMS,groups)])
    ax.set_ylabel("Predicted " + ENERGY + " (eV)")
    ax.set_title("Hydrogen adsorption free energies", loc="left", fontweight="bold", pad=14)
    ax.grid(axis="y", color="#EDF0F2")
    top = max(max(y) for y in groups)
    for x, model, m in zip(pos, SYSTEMS, means):
        ax.text(x, top+.14, f"{m:.3f}", ha="center", color=COLORS[model], fontweight="bold")
    ax.set_ylim(top=top+.45)
    ax.legend(loc="lower left", fontsize=9)
    export_figure(fig, SCREEN / "distributions")


def main():
    model = load_model()
    sites = read_table(PRED / "Prediction.xlsx", "Sites", 2026, "Site")
    areas = read_table(PRED / "Prediction.xlsx", "Areas", 5, "Model")
    if set(sites.Model) != set(SYSTEMS) or sites.groupby("Model").size().to_dict() != dict(zip(areas.Model,areas.Sites)):
        raise ValueError("Check model names and site counts")
    results = sites[["No", "Site", "Model", "Atom_ID", "Element", "Clean_POSCAR", "Parent_HE_ID", "Neighbors"]].copy()
    results["Prediction_eV"] = predict(sites, model)
    results["In_training"] = sites.Site.isin(model["train_sites"])
    results["Rank_ascending"] = results.groupby("Model").Prediction_eV.rank(method="min").astype(int)
    # Marginal range flags are diagnostics only. No site is removed or clipped.
    x = numbers(sites, model["features"])
    outside = (x < np.asarray(model["minimum"])-1e-9) | (x > np.asarray(model["maximum"])+1e-9)
    results["Outside_count"] = outside.sum(axis=1)
    results["Outside_terms"] = [" | ".join(np.array(model["features"])[mask]) for mask in outside]
    groups, stats, wide = [], [], {}
    for name in SYSTEMS:
        sub = results[results.Model == name]
        v = sub.Prediction_eV.to_numpy()
        groups.append(v)
        wide[name] = pd.Series(v)
        stats.append(dict(Model=name, N=len(v), Mean_eV=v.mean(), SD_eV=v.std(ddof=1),
                          Min_eV=v.min(), Q1_eV=np.quantile(v,.25), Median_eV=np.median(v),
                          Q3_eV=np.quantile(v,.75), Max_eV=v.max(), N_negative=(v < 0).sum(),
                          N_0_to_080=((v >= 0) & (v <= .80)).sum(),
                          N_0_to_123=((v >= 0) & (v <= 1.23)).sum(),
                          N_outside=(sub.Outside_count > 0).sum()))
    summary = pd.DataFrame(stats)
    write_csv(results, SCREEN / "site_predictions.csv")
    write_csv(summary, SCREEN / "distribution_summary.csv")
    write_csv(pd.DataFrame(wide), SCREEN / "violin_data.csv")
    distribution_plot(groups, summary.Mean_eV.to_numpy())
    print(summary[["Model","N","Mean_eV","Median_eV","N_outside"]].round(5).to_string(index=False))


if __name__ == "__main__":
    main()
