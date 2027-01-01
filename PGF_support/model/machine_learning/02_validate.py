"""Score 27 withheld sites. Two HE parent controls are reported separately."""
from pgf import HERE, RESULT, load_model, read_table, predict, metrics, write_csv, parity
import pandas as pd


def evaluate(rows, model):
    overlap = set(rows.Site).intersection(model["train_sites"])
    if overlap:
        raise ValueError(f"Training sites present in validation: {overlap}")
    table = rows[["No", "Site", "Model", "Environment", "DFT_eV", "Paired_HE", "NPS_comparison"]].copy()
    table["Prediction_eV"] = predict(rows, model)
    table["Error_eV"] = table.Prediction_eV - table.DFT_eV
    table["Absolute_error_eV"] = table.Error_eV.abs()
    return table


def main():
    model = load_model()
    file = HERE / "Validation.xlsx"
    test = evaluate(read_table(file, "Test", 27), model)
    controls = evaluate(read_table(file, "Known", 2), model)
    union = pd.concat([test, controls], ignore_index=True)
    if union.Site.duplicated().any() or set(controls.Site) != {"HE_PGF_C096", "HE_PGF_C106"}:
        raise ValueError("Check the separation between test sites and previously known controls")
    me = test.Model == "ME_PGF"
    stats = [metrics(test, "All test sites"), metrics(test[me], "ME-PGF"),
             metrics(test[~me], "HE series"), metrics(test[test.Model == "HE_PGF"], "HE-PGF"),
             metrics(test[test.Model.str.startswith("HE_PGF_no")], "Three derivatives")]
    scores = pd.DataFrame(stats)
    print(scores.round(5).to_string(index=False))
    write_csv(test, RESULT / "test_27.csv")
    write_csv(controls, RESULT / "known_2.csv")
    write_csv(scores, RESULT / "test_scores.csv")
    parity(test, "DFT validation at selected sites", RESULT / "test_27", by_model=True)

    # Reassemble the two DFT comparisons from the test and known sheets.
    nps = union[union.NPS_comparison == 1].copy()
    nps["Model_mean_eV"] = nps.groupby("Model").DFT_eV.transform("mean")
    write_csv(nps, RESULT / "NPS_8.csv")
    paired = union[union.Paired_HE == 1].copy()
    parent = ["N", "P", "S", "B", "F", "B+F"]
    if len(paired) != 24 or len(nps) != 8:
        raise ValueError("Check the paired and N/P/S flags in Validation.xlsx")
    pivot = paired.pivot(index="Environment", columns="Model", values="DFT_eV").loc[parent]
    pivot = pivot[["HE_PGF", "HE_PGF_noB", "HE_PGF_noF", "HE_PGF_noBF"]]
    if pivot.isna().any().any():
        raise ValueError("Incomplete six-site matching")
    paired["Reference_site"] = paired.Environment.map(
        paired[paired.Model == "HE_PGF"].set_index("Environment").Site)
    paired["Delta_vs_HE_eV"] = paired.DFT_eV - paired.Environment.map(pivot.HE_PGF)
    paired["Model_mean_eV"] = paired.groupby("Model").DFT_eV.transform("mean")
    write_csv(paired.sort_values(["Reference_site", "Model"]), RESULT / "matched_24.csv")
    write_csv(pivot.reset_index(), RESULT / "DFT_comparison.csv")


if __name__ == "__main__":
    main()
