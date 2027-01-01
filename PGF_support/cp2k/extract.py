"""Build all 58 clean-site descriptors without reading any reference ML workbook."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd

from spectra import ROOT, CHANNELS, geometry, process
from local_features import calculate, charge_files

SYSTEMS = ["ME_PGF","HE_PGF","HE_PGF_noB","HE_PGF_noF","HE_PGF_noBF"]
FIELDS = pd.read_csv(ROOT/"descriptors.csv")
CANDIDATES = FIELDS.sort_values("Candidate_order").Descriptor.tolist()
FINAL = FIELDS.dropna(subset=["Final_order"]).sort_values("Final_order").Descriptor.tolist()
EXTRA = [k for k in CANDIDATES if k not in FINAL]


def save(frame, path):
    path.parent.mkdir(parents=True,exist_ok=True)
    frame.to_csv(path,index=False,encoding="utf-8-sig",float_format="%.16g")


def fold_images(rec,source):
    model, repeat = rec.Model, rec.repeat_xy
    box,elements,xyz,pbc = geometry(model,"base")
    large,symbols,pos,axes = geometry(model,"pdos")
    np.testing.assert_allclose(large[:2],repeat*box[:2],atol=1.e-5,rtol=0)
    if axes!="XY" or pbc!="XY":
        raise ValueError(f"{model}: expected a two-dimensional slab")
    delta = pos[:,None]-xyz
    shift = np.rint((delta @ np.linalg.inv(box))[:,:,:2]).astype(int)
    distance = np.linalg.norm(delta - shift @ box[:2],axis=2)
    matches = (distance<1e-4) & (symbols[:,None]==elements)
    if not ((matches.sum(axis=1)==1).all() and (matches.sum(axis=0)==repeat**2).all()):
        raise ValueError(f"{model}: atom correspondence is not unique")
    ids = matches.argmax(axis=1)
    rows = np.arange(len(pos))
    translations = shift[rows,ids]
    if len(np.unique(np.column_stack((ids,translations%repeat)),axis=0))!=len(pos):
        raise ValueError(f"{model}: repeated image index")
    mapped = pd.DataFrame(dict(Model=model,Image_atom=rows+1,Atom_ID=ids+1,Element=symbols,
                                Shift_A=translations[:,0],Shift_B=translations[:,1],
                                Error_A=distance[rows,ids]))
    feats = pd.read_csv(source/(rec.pdos+".csv.gz"),float_precision="round_trip")
    np.testing.assert_array_equal(feats.pop("element"),symbols)
    np.testing.assert_array_equal(feats.pop("image_atom"),rows+1)
    for label in CHANNELS:
        m0,m1 = feats.pop(label+"_M0"),feats.pop(label+"_M1")
        if np.any(m0<=0):
            raise ValueError(f"{model}: no occupied {label} weight")
        feats[label+"_occupied_center_eV"] = m1/m0
    # The occupied center is a ratio per image. Average those ratios, not their components.
    averaged = feats.groupby(ids,sort=True).mean().reset_index(drop=True)
    info = pd.read_csv(source/(rec.pdos+".audit.csv")).iloc[0].to_dict()
    if info["model"]!=model or info["n_atoms"]!=len(symbols):
        raise ValueError(f"{model}: projection metadata mismatch")
    info.update(base_atoms=len(xyz),images_per_atom=repeat**2,max_image_error_A=mapped.Error_A.max())
    return averaged, mapped, info


def original_charges(rec,paths):
    pbed, hec, large = paths
    if rec.repeat_xy>1:
        q = hec/"charge fluctuation"
        def charge_path(prefix, extension):
            name = rec.Base + extension
            preferred = q / prefix / name
            if preferred.is_file():
                return preferred
            # Older archives have localized suffixes after each method name.
            matches = [folder / name for folder in q.iterdir()
                       if folder.name.lower().startswith(prefix) and (folder / name).is_file()]
            if len(matches) != 1:
                raise ValueError(f"Expected one {prefix} file for {name} under {q}")
            return matches[0]
        return charge_path("hirshfeld",".out"), charge_path("repeat",".chg")
    if rec.Base.startswith("HECno"):
        q = pbed/"qiaochu"
        return q/(rec.Base+"WF.out"),q/(rec.Base+"resp-RESP_CHARGES.resp")
    prefix = "HEC5" if rec.Base=="HEC" else rec.Base
    return large/(rec.Base+".out"),large/(prefix+"-RESP_CHARGES.resp")


def extract(models,source,charge_dir,dest,archive=None):
    frames, mapping, audits = [],[],[]
    for rec in models.itertuples():
        paths = original_charges(rec,archive) if archive else charge_files(rec,charge_dir)
        local = calculate(rec.Model,*paths)
        pdos, images, meta = fold_images(rec,source)
        frame = pd.concat([local,pdos],axis=1)
        if not np.isfinite(frame[CANDIDATES].to_numpy()).all():
            raise ValueError(f"{rec.Model}: missing/invalid feature")
        frames.append(frame)
        mapping.append(images)
        audits.append(meta)
    atoms = pd.concat(frames,ignore_index=True)
    if atoms.Site.duplicated().any():
        raise ValueError("Duplicate site ID")
    cols = ["Site","Model","Atom_ID","Element","Neighbors","Candidate","hirshfeld_spin"]
    save(atoms[cols+CANDIDATES],dest/"all_atoms.csv")
    save(pd.concat(mapping,ignore_index=True),dest/"image_map.csv")
    save(pd.DataFrame(audits),dest/"spectral_checks.csv")
    print(f"{len(models)} slabs, {len(atoms)} original atoms, {len(CANDIDATES)} descriptors.")
    return atoms


def datasets(atoms,dest):
    samples = pd.read_csv(ROOT/"samples.csv")
    obs = samples.merge(atoms,how="left",on=["Site","Model","Atom_ID"],validate="many_to_one")
    if not np.isfinite(obs[CANDIDATES].to_numpy()).all():
        raise ValueError("Some adsorption centers were not mapped to clean atoms")
    for sheet,n in [("Train",236),("Test",27),("Known",2)]:
        selected = obs.loc[obs.Set==sheet]
        if len(selected)!=n:
            raise ValueError(f"Check {sheet} site IDs")
        save(selected[["No","Site"]+FINAL],dest/(sheet+".csv"))
        if sheet=="Train":
            save(selected[["No","Site"]+EXTRA],dest/"Additional.csv")
    selection = pd.concat([atoms.loc[atoms.Model.eq(model)&atoms.Candidate].sort_values("Atom_ID")
                           for model in SYSTEMS],ignore_index=True)
    counts = selection.groupby("Model").size().loc[SYSTEMS]
    np.testing.assert_array_equal(counts,[414,403,403,403,403])
    selection.insert(0,"No",np.arange(1,len(selection)+1))
    save(selection[["No","Site","Model"]+FINAL],dest/"Sites.csv")
    areas = []
    for model,n in counts.items():
        cell = geometry(model,"base")[0]
        areas.append(dict(Model=model,Area_one_face_A2=np.linalg.norm(np.cross(*cell[:2])),Sites=n))
    save(pd.DataFrame(areas),dest/"Areas.csv")
    print(f"Training 236 + test 27 + controls 2. Prediction sites: {len(selection)}.")


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    modes=parser.add_mutually_exclusive_group()
    modes.add_argument("--raw",type=Path,help="Directory with pdos/ and charge/ subdirectories")
    modes.add_argument("--archive",nargs=3,type=Path,metavar=("PBED","HEC","LARGE"),
                       help="Paths to the original PBED, HEC and large-slab directories")
    parser.add_argument("--spectral",type=Path,help="Use a previously generated directory of orbital moments")
    parser.add_argument("--charges",type=Path,help="Use original CP2K output files in this directory")
    parser.add_argument("--multiwfn",help="Path to the Multiwfn executable for --raw")
    parser.add_argument("--resume",action="store_true",help="Reuse moments in work/spectral if source files are unchanged")
    parser.add_argument("--skip-multiwfn",action="store_true",help="Run Python projections only in raw mode")
    parser.add_argument("--dest",type=Path,default=ROOT/"results")
    parser.add_argument("--check",action="store_true",help="After extraction, compare against the three Excel workbooks")
    args=parser.parse_args()
    models=pd.read_csv(ROOT/"systems.csv")
    if args.raw or args.archive:
        if args.spectral or args.charges:
            parser.error("Use either raw data or the individual --spectral / --charges options")
        src = ROOT/"work/spectral"
        charge_dir = args.raw/"charge" if args.raw else None
        pbed = args.raw/"pdos" if args.raw else args.archive[0]
        process(pbed,src,models,args.multiwfn,args.skip_multiwfn,args.resume)
    else:
        if args.multiwfn or args.skip_multiwfn or args.resume:
            parser.error("--multiwfn, --skip-multiwfn and --resume require --raw or --archive")
        src = args.spectral or ROOT/"intermediate/spectral"
        charge_dir = args.charges
    atoms=extract(models,src,charge_dir,args.dest,args.archive)
    datasets(atoms,args.dest)
    if args.check:
        from compare import compare
        compare(args.dest,ROOT.parent/"model")


if __name__=="__main__":
    main()
