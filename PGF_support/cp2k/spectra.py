"""SCPA weights from CP2K Molden, and independent Multiwfn curve validation."""
import argparse
from pathlib import Path
import re
import shutil
import subprocess
import tempfile
import time
import hashlib
from functools import lru_cache

import numpy as np
import pandas as pd
from scipy.special import ndtr

ROOT = Path(__file__).resolve().parent
HA = 27.211386245988
SIGMA = 0.5 / np.sqrt(8*np.log(2))
CHANNELS = ["total","p","pz"]


@lru_cache(None)
def _tables():
    cells = pd.read_csv(ROOT/"cells.csv",float_precision="round_trip").set_index(["Model","role"])
    xyz = pd.read_csv(ROOT/"coordinates.csv.gz",float_precision="round_trip")
    return cells, xyz.groupby(["Model","role"])


def geometry(model,role):
    cells,xyz = _tables()
    record = cells.loc[(model,role)]
    vectors = [a+j for a in "ABC" for j in "xyz"]
    box = record[vectors].to_numpy(dtype=float).reshape(3,3)
    atoms = xyz.get_group((model,"base" if role=="charge" else role)).sort_values("Atom_ID")
    if not np.array_equal(atoms.Atom_ID,np.arange(int(record.n_atoms))+1):
        raise ValueError(f"{model} {role}: atom numbering")
    return box,atoms.element.to_numpy(),atoms[["x","y","z"]].to_numpy(),record.periodic


def check_header(header, symbols, pos):
    rows = [s.split() for s in header.split("[Atoms] AU")[1].split("[GTO]")[0].splitlines() if s.strip()]
    xyz = np.array([row[3:6] for row in rows], float) * 0.529177210903
    error = np.linalg.norm(xyz - pos, axis=1).max()
    if (not np.array_equal([row[0] for row in rows], symbols) or error > 1e-4 or
            not np.array_equal([int(row[1]) for row in rows], np.arange(1, len(pos) + 1))):
        raise ValueError(f"Molden versus INP atom mismatch, max {error} A")
    # DZVP with spherical d. H has s s x y z, other atoms add x y z d[5].
    gto = header.split("[GTO]")[1].split("[5D7F]")[0]
    blocks = re.split(r"(?m)^[ \t]*(\d+)[ \t]+0[ \t]*$", gto)
    if "[5D7F]" not in header or len(blocks) != 2 * len(pos) + 1:
        raise ValueError("Unexpected GTO layout")
    for i, block in enumerate(blocks[2::2], 1):
        shells = re.findall(r"(?m)^[ \t]*([a-z]+)\s+\d+", block)
        expected = "ssp" if np.asarray(symbols)[i - 1] == "H" else "ssppd"
        if int(blocks[2*i-1]) != i or shells != list(expected):
            raise ValueError(f"Unexpected shells at atom {i}: {shells}")
    return error


def project(name, source, symbols, pos):
    path = source / f"{name}-MOS-1_0.molden"
    log = (source / f"{name}.out").read_text()
    if "PROGRAM ENDED AT" not in log or "SCF run converged" not in log or "SCF run NOT converged" in log:
        raise ValueError(f"{name} incomplete SCF")
    ef = np.array(re.findall(r"Fermi Energy \[eV\]\s*:\s*(\S+)", log), float)
    counts = np.array(re.findall(r"Number of molecular orbitals:\s*(\d+)", log), int)
    electrons = np.array(re.findall(r"Number of electrons:\s*(\d+)", log), int)
    if ef.size != 2 or counts.size != 2 or electrons.size != 2 or np.ptp(ef) > 1e-4:
        raise ValueError(f"{name} spin channels or Fermi energy")
    data = path.read_bytes()
    digest = hashlib.sha256(data).hexdigest()
    header, body = data.split(b"[MO]", 1)
    del data
    error = check_header(header.decode("ascii"), symbols, pos)
    widths = np.where(np.asarray(symbols) == "H", 5, 13)
    size = widths.sum()
    first = np.cumsum(widths) - widths
    heavy = widths == 13
    weights = np.empty((counts.sum(), 3, len(pos)), dtype=np.float64)
    energies = np.empty(counts.sum())
    occupations = np.empty(counts.sum())
    spins = np.repeat(["Alpha", "Beta"], counts)
    starts = [m.start() for m in re.finditer(b"Ene=", body)] + [len(body)]
    if len(starts) != counts.sum() + 1:
        raise ValueError(f"{name} incomplete orbital set")
    for i in range(len(energies)):
        energy, spin, occ, text = body[starts[i]:starts[i+1]].split(b"\n", 3)
        if spin.split()[1].decode() != spins[i]:
            raise ValueError(f"{name} spin order at MO {i+1}")
        spin_index = 0 if i < counts[0] else 1
        energies[i] = float(energy.split()[1]) * HA - ef[spin_index]
        occupations[i] = float(occ.split()[1])
        # Sparse coefficient lists omit values below CP2K's printing threshold.
        values = np.fromstring(text, sep=" ").reshape(-1, 2)
        indices = values[:, 0].astype(int) - 1
        if indices[0] < 0 or indices[-1] >= size or np.any(np.diff(indices) <= 0):
            raise ValueError(f"{name} invalid AO indices")
        squared = np.zeros(size)
        squared[indices] = values[:, 1] ** 2
        squared /= squared.sum()
        weights[i, 0] = np.add.reduceat(squared, first)
        weights[i, 1] = squared[first+2] + squared[first+3] + squared[first+4]
        weights[i, 2] = squared[first+4]
        extra = first[heavy] + 5
        weights[i, 1, heavy] += squared[extra] + squared[extra+1] + squared[extra+2]
        weights[i, 2, heavy] += squared[extra+2]
    # With spin relaxation the final fractional populations can exchange electrons.
    if (np.any((occupations < 0) | (occupations > 1)) or
            not np.isclose(occupations.sum(), electrons.sum(), atol=1e-3, rtol=0)):
        raise ValueError(f"{name} electron count")
    if not np.allclose(weights[:, 0].sum(axis=1), 1, rtol=0, atol=1e-10):
        raise ValueError(f"{name} projection normalization")
    return dict(energy=energies, weight=weights, occ=occupations, ef=ef, counts=counts, xyz_error=error,sha256=digest)


def gaussian(offset):
    return np.exp(-0.5 * (offset / SIGMA)**2) / (np.sqrt(2 * np.pi) * SIGMA)


def moments(e, occ, weight):
    """Store window integrals and both moments for the occupied center, before image averaging."""
    columns = {}
    for channel, w in zip(CHANNELS, weight.transpose(1,0,2)):
        columns[f"{channel}_DOS_EF_per_eV"] = gaussian(e) @ w
        for width, label in [(0.5, "0p5"),(1., "1")]:
            for side, lo, hi in [("below",-width,0),("above",0,width)]:
                integral = ndtr((hi-e)/SIGMA) - ndtr((lo-e)/SIGMA)
                columns[f"{channel}_{side}_{label}eV"] = integral @ w
        columns[f"{channel}_M0"] = occ @ w
        columns[f"{channel}_M1"] = (occ * e) @ w
    return pd.DataFrame(columns)


def check_multiwfn(executable, molden, ef, result, atom):
    # Matches the DOS menu of the Multiwfn version specified in README.md.
    commands = (f"10\n-6\n{-ef:.6f}\n-1\n3\ncond\n{atom}\n\nZ\nq\n4\na {atom}\nq\n"
                "5\ncond\n\n\nP\nq\nq\n2\n-30,20,5\n6\n3\n0\n3\n0\n-10\nq\n")
    with tempfile.TemporaryDirectory(prefix="pgf_") as temp:
        path = Path(temp)
        (path/"settings.ini").write_text("  isilent= 1\n  nthreads= 2\n",encoding="ascii")
        with (path/"probe.log").open("wb") as log:
            proc = subprocess.run([executable, str(molden.resolve())], input=commands.encode(), cwd=path,
                                  stdout=log, stderr=subprocess.STDOUT, timeout=900)
        if proc.returncode or not (path/"DOS_curve.txt").exists():
            raise RuntimeError("Multiwfn DOS export failed. Check menu/version. " +
                               (path/"probe.log").read_bytes()[-1200:].decode(errors="replace"))
        reference = np.loadtxt(path/"DOS_curve.txt")
    grid = np.linspace(-30.,20.,len(reference))
    np.testing.assert_allclose(grid, reference[:,0], atol=6e-6, rtol=0)
    w, e = result["weight"],result["energy"]
    p = np.column_stack((w[:,0].sum(axis=1), w[:,2,atom-1], w[:,0,atom-1], w[:,1].sum(axis=1)))
    calc = .1 * (gaussian(grid[:,None]-e) @ p)
    ref = reference[:,[1,4,5,6]]
    err = np.max(np.abs(calc-ref),axis=0) / np.max(ref,axis=0)
    if not np.isfinite(err).all() or err.max()>1.e-3:
        raise ValueError(f"Multiwfn curve check failed: {err}")
    return dict(zip(["TDOS","atom_pz","atom_total","p_total"],err))


def exported_dos(source, name, result):
    """Check previous Multiwfn total and all-p curves exported separately by spin."""
    stem = source / (name+"-MOS-1_0")
    ref = np.loadtxt(f"{stem}_alpha.txt",usecols=(0,1,2))
    beta = np.loadtxt(f"{stem}_beta.txt",usecols=(0,1,2))
    grid = np.linspace(-30,20,len(ref))
    for column in (ref[:,0],beta[:,0]):
        np.testing.assert_allclose(column,grid,rtol=0,atol=6.e-6)
    y = ref[:,1:]+beta[:,1:]
    w = result["weight"][:,:2].sum(axis=2)
    estimate = .1 * (gaussian(grid[:,None]-result["energy"]) @ w)
    err = np.abs(estimate-y).max(axis=0)/y.max(axis=0)
    if not np.isfinite(err).all() or err.max()>1.e-3:
        raise ValueError(f"Exported DOS mismatch: {err}")
    return dict(TDOS=err[0],p_total=err[1])


def generate(source, dest, model, name, multiwfn, check_id, exported=False):
    t = time.time()
    box, symbols, pos, axes = geometry(model,"pdos")
    molden = source / (name+"-MOS-1_0.molden")
    result = project(name, source, symbols, pos)
    e,occ,w = result["energy"],result["occ"],result["weight"]
    nalpha = result["counts"][0]
    if min(e[:nalpha].max(), e[nalpha:].max()) < 1+5*SIGMA:
        raise ValueError(f"{model}: insufficient unoccupied orbitals")
    meta = dict(model=model, dataset=name, n_atoms=len(pos), ef_alpha_eV=result["ef"][0],
                ef_beta_eV=result["ef"][1], n_mos=len(e), n_electrons=occ.sum(),
                xyz_error_A=result["xyz_error"], molden_sha256=result["sha256"])
    if exported:
        meta.update(**exported_dos(source,name,result))
    elif multiwfn:
        meta.update(check_atom=check_id, **check_multiwfn(multiwfn,molden,result["ef"][-1],result,check_id))
    data = moments(e,occ,w)
    data.insert(0,"element",symbols)
    data.insert(0,"image_atom",np.arange(len(symbols))+1)
    dest.mkdir(parents=True,exist_ok=True)
    temp = dest/(name+".tmp")
    data.to_csv(temp,index=False,float_format="%.17g",compression={"method":"gzip","mtime":0})
    temp.replace(dest/(name+".csv.gz"))
    pd.DataFrame([meta]).to_csv(dest/(name+".audit.csv"),index=False)
    print(model, len(symbols), len(e), round(time.time()-t,1),"s",flush=True)


def process(source,dest,models,multiwfn=None,skip=False,resume=False,exported=False):
    exe = None if skip or exported else (shutil.which(multiwfn) if multiwfn else
                                         shutil.which("Multiwfn") or shutil.which("Multiwfn.exe"))
    if not exe and not skip and not exported:
        raise FileNotFoundError("Specify --multiwfn PATH or explicitly choose --skip-multiwfn.")
    for rec in models.itertuples():
        done = dest/(rec.pdos+".audit.csv")
        if resume and done.exists() and (dest/(rec.pdos+".csv.gz")).exists():
            if skip or ("TDOS" if exported else "atom_pz") in pd.read_csv(done).columns:
                continue
        generate(source,dest,rec.Model,rec.pdos,exe,rec.check_atom,exported)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--pbed",type=Path,default=ROOT/"raw/pdos")
    p.add_argument("--dest",type=Path,default=ROOT/"work/spectral")
    p.add_argument("--multiwfn")
    mode=p.add_mutually_exclusive_group()
    mode.add_argument("--skip-multiwfn",action="store_true")
    mode.add_argument("--exported",action="store_true",help="Check existing Multiwfn alpha and beta exports")
    p.add_argument("--resume",action="store_true", help="Reuse partial results only if sources are unchanged")
    p.add_argument("--only",nargs="+")
    args=p.parse_args()
    tbl=pd.read_csv(ROOT/"systems.csv")
    if args.only:
        if not set(args.only).issubset(tbl.Model):
            raise ValueError("Use exact Model names from systems.csv")
        tbl=tbl[tbl.Model.isin(args.only)]
    process(args.pbed,args.dest,tbl,args.multiwfn,args.skip_multiwfn,args.resume,args.exported)
