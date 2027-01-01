"""Compute signed H adsorption free energy from two slab energies and an H2 reference."""
from pathlib import Path
import argparse
import re

HA_EV = 27.211386245988


def corrected(file,reference=False):
    text=file.read_text(encoding="utf-8-sig",errors="replace")
    if ("PROGRAM ENDED AT" not in text or "[ABORT]" in text or
        "SCF run converged" not in text or "SCF run NOT converged" in text):
        raise ValueError(f"{file}: SCF or job not complete")
    run = re.findall(r"GLOBAL\| Run type\s+(\S+)",text)
    allowed = {"ENERGY"}
    if reference and "GEOMETRY OPTIMIZATION COMPLETED" in text:
        allowed.add("GEO_OPT")
    if not run or run[-1] not in allowed:
        raise ValueError(f"{file}: expected a single-point ENERGY calculation")
    def last(pattern):
        matches=re.findall(pattern,text)
        if not matches:
            raise ValueError(f"{file}: missing {pattern}")
        return float(matches[-1])
    total=last(r"ENERGY\|.*?\[hartree\]\s+([-+.\dEe]+)")
    entropy=last(r"Electronic entropic energy:\s+([-+.\dEe]+)")
    count=int(last(r"- Atoms:\s+(\d+)"))
    return total-0.5*entropy,count


def evaluate(slab,ads,h2):
    a,n = corrected(slab)
    b,m = corrected(ads)
    h,k = corrected(h2,reference=True)
    if m!=n+1 or k!=2:
        raise ValueError("Expected the adsorbed structure to contain one extra atom and H2 two atoms")
    energy=(b-a-h/2)*HA_EV
    return energy,energy+.24


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for key in ("clean_slab","slab_with_H","hydrogen_molecule"):
        parser.add_argument(key,type=Path)
    args=parser.parse_args()
    de,dg=evaluate(args.clean_slab,args.slab_with_H,args.hydrogen_molecule)
    print(f"Delta E = {de:+.10f} eV\nDelta G_H* = {dg:+.10f} eV")
