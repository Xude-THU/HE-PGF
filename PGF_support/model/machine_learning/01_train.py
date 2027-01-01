"""Train the fixed 31-term model and independently assess the screening procedure by grouped CV."""
import json
import numpy as np
import pandas as pd
from pgf import HERE, RESULT, read_table, numbers, write_csv, metrics, predict, parity

ALPHA = 100.0
KEY = ["Model", "Atom_ID"]


def fit(frame, candidates):
    # Only sites in this fold enter the scaler and the within-substrate regression.
    groups = frame.groupby("Model", sort=False)
    spread = groups[candidates].max() - groups[candidates].min()
    columns = [k for k in candidates if (spread[k] > 1e-9).sum() >= 2]
    x = numbers(frame, columns)
    y = numbers(frame, "DFT_eV")
    weights = 1.0 / frame.groupby(KEY)["No"].transform("size").to_numpy()
    mu = np.average(x, axis=0, weights=weights)
    scale = np.sqrt(np.average((x - mu)**2, axis=0, weights=weights))
    z = (x - mu) / scale
    xc, yc = z.copy(), y.copy()
    slope_weight = weights.copy()
    for ids in groups.indices.values():
        w = weights[ids]
        xc[ids] -= np.average(z[ids], axis=0, weights=w)
        yc[ids] -= np.average(y[ids], weights=w)
        slope_weight[ids] /= w.sum()
    # Preserve the effective site count so that alpha has the original scale.
    slope_weight *= weights.sum() / slope_weight.sum()
    gram = xc.T @ (slope_weight[:, None] * xc)
    beta = np.linalg.solve(gram + ALPHA * np.eye(len(columns)), xc.T @ (slope_weight * yc))
    intercept = float(np.average(y - z @ beta, weights=weights))
    return dict(features=columns, alpha=ALPHA, mean=mu.tolist(), scale=scale.tolist(),
                standardized_coefficient_eV=beta.tolist(), intercept_eV=intercept,
                minimum=x.min(axis=0).tolist(), maximum=x.max(axis=0).tolist())


def select_terms(frame, candidates):
    initial = fit(frame, candidates)
    pairs = zip(initial["features"], initial["standardized_coefficient_eV"])
    corr = frame[candidates].corr().abs()
    chosen = []
    for key, beta in sorted(pairs, key=lambda item: -abs(item[1])):
        if abs(beta) >= 0.020 and not any(corr.at[key, other] >= 0.98 for other in chosen):
            chosen.append(key)
    return chosen


def main():
    path = HERE / "Training.xlsx"
    base = read_table(path, "Train", 236)
    extra = read_table(path, "Additional", 236)
    desc = read_table(path, "Descriptors", 58, "Descriptor")
    candidates = desc.sort_values("Candidate_order").Descriptor.tolist()
    selected = desc[desc.Final_order != ""].sort_values("Final_order").Descriptor.tolist()
    df = base.merge(extra, on=["No", "Site"], how="left", validate="one_to_one")
    numbers(df, candidates + ["DFT_eV"])
    if len(selected) != 31 or df.Model.nunique() != 31 or len(df.drop_duplicates(KEY)) != 235:
        raise ValueError("Check the descriptor list, substrate IDs and repeated site")
    # The 31 columns were fixed using the first 226 records before 10 HE labels were added.
    earlier = df[df.Model != "HE_PGF"]
    if len(earlier) != 226:
        raise ValueError("Expected 226 pre-HE training records")
    recovered = select_terms(earlier, candidates)
    print(f"Feature screening on 226 records: {len(recovered)} retained.")
    if recovered != selected:
        print("Screening differs from the archived order. Using the prescribed Final_order list.")
    model = fit(base, selected)
    if model["features"] != selected:
        raise ValueError("Some final features lack support on two training substrates")
    model["train_sites"] = sorted(base.Site.unique())
    model["training_records"] = len(base)
    model["training_substrates"] = int(base.Model.nunique())
    RESULT.mkdir(exist_ok=True)
    (RESULT / "ridge.json").write_text(json.dumps(model, indent=2, allow_nan=False), encoding="utf8")
    coef = pd.DataFrame({"Descriptor": selected, "Mean": model["mean"], "SD": model["scale"],
                         "Coefficient_eV_per_SD": model["standardized_coefficient_eV"],
                         "Train_min": model["minimum"], "Train_max": model["maximum"]})
    write_csv(coef, RESULT / "coefficients.csv")

    # Each fold independently reselects features from all 58 using its training portion.
    cv = df[["No", "Site", "Model", "DFT_eV"]].copy()
    terms = []
    for slab in df.Model.unique():
        held = df.Model.eq(slab)
        fold = df.loc[~held]
        kept = select_terms(fold, candidates)
        local = fit(fold, kept)
        cv.loc[held, "Prediction_eV"] = predict(df.loc[held], local)
        terms.append({"Held_out": slab, "N_terms": len(kept), "Descriptors": " | ".join(kept)})
    cv["Error_eV"] = cv.Prediction_eV - cv.DFT_eV
    write_csv(pd.DataFrame(terms), RESULT / "fold_features.csv")
    write_csv(cv, RESULT / "grouped_cv.csv")
    score = metrics(cv, "Leave one substrate out")
    write_csv(pd.DataFrame([score]), RESULT / "grouped_scores.csv")
    parity(cv, "Leave-one-substrate-out validation", RESULT / "grouped_cv")
    print(f"Ridge intercept {model['intercept_eV']:.9f} eV. Grouped CV MAE {score['MAE_eV']:.6f} eV, R2 {score['R2']:.6f}")


if __name__ == "__main__":
    main()
