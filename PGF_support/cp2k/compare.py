"""Read-only comparison with the archived Excel workbooks, after feature generation."""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parent
ATOL=1.e-8


def compare(dest,model):
    results = []
    for stem, tabs in [("machine_learning/Training",["Train","Additional"]),
                       ("machine_learning/Validation",["Test","Known"]),
                       ("prediction/Prediction",["Sites","Areas"])]:
        file = model/(stem+".xlsx")
        with pd.ExcelFile(file,engine="openpyxl") as book:
            dictionary=book.parse("Descriptors")
            final=dictionary.dropna(subset=["Final_order"]).sort_values("Final_order").Descriptor.tolist()
            extra=dictionary.loc[dictionary.Final_order.isna()].sort_values("Candidate_order").Descriptor.tolist()
            for sheet in tabs:
                expected = book.parse(sheet)
                actual = pd.read_csv(dest/(sheet+".csv"),float_precision="round_trip")
                keys = ["Model"] if sheet=="Areas" else ["No","Site"]
                if sheet=="Sites":
                    keys.append("Model")
                cols = ["Area_one_face_A2","Sites"] if sheet=="Areas" else (extra if sheet=="Additional" else final)
                if len(cols)!={"Areas":2,"Additional":27}.get(sheet,31) or list(actual)!=keys+cols:
                    raise ValueError(f"Check column order in {sheet}")
                for key in keys:
                    np.testing.assert_array_equal(actual[key].to_numpy(),expected[key].to_numpy(),err_msg=sheet+" "+key)
                for key in cols:
                    a = actual[key].to_numpy(dtype=float)
                    b = expected[key].to_numpy(dtype=float)
                    if not np.isfinite([a,b]).all():
                        raise ValueError(f"Non-finite {sheet} {key}")
                    err = np.abs(a-b)
                    worst=int(err.argmax())
                    results.append(dict(Workbook=file.name,Sheet=sheet,Column=key,Rows=len(a),
                                        Max_abs_error=err.max(),Mean_abs_error=err.mean(),
                                        Worst_ID=(actual.Model if sheet=="Areas" else actual.Site).iloc[worst],
                                        Outside_tolerance=int((err>ATOL).sum())))
    df=pd.DataFrame(results)
    df.to_csv(dest/"comparison.csv",index=False,encoding="utf-8-sig")
    for sheet,part in df.groupby("Sheet",sort=False):
        print(f"{sheet:11s} {part.Rows.iloc[0]:4d} rows x {len(part):2d} columns, "
              f"max abs. difference {part.Max_abs_error.max():.3g}, failed {part.Outside_tolerance.sum()}")
    if df.Outside_tolerance.sum():
        print(df[df.Outside_tolerance>0].to_string(index=False))
        raise ValueError("Differences above 1e-8. Inspect comparison.csv.")
    print("PASS. Verified", df.loc[df.Sheet!='Areas','Rows'].sum(),"descriptor values.")


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--dest",type=Path,default=ROOT/"results")
    ap.add_argument("--model",type=Path,default=ROOT.parent/"model")
    args=ap.parse_args()
    compare(args.dest,args.model)
