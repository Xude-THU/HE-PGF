"""Clean-cell charges, periodic geometry and first- and second-shell descriptors."""
from collections import deque
from itertools import product
import re

import numpy as np
import pandas as pd

from spectra import geometry, ROOT

RADII = {"H": .31, "B": .84, "C": .76, "N": .71, "O": .66, "F": .57, "P": 1.07, "S": 1.05}


def read_charges(model,log,repeat):
    box,symbols,pos,_ = geometry(model,"charge")
    text = log.read_text(encoding="utf-8-sig",errors="replace")
    if not all(s in text for s in ("SCF run converged","PROGRAM ENDED AT")) or "SCF run NOT converged" in text:
        raise ValueError(f"{model}: incomplete SCF output")
    lengths = re.findall(r"CELL\| Vector [abc] \[angstrom\]:.*?=\s*([\d.]+)",text)
    np.testing.assert_allclose(np.asarray(lengths[-3:],float),np.linalg.norm(box,axis=1),atol=2.e-6,rtol=0)
    def rows(section,pattern):
        return [l.split() for l in section.splitlines() if re.match(pattern,l)]
    def order(values,index,element):
        if ([int(t[index]) for t in values]!=list(range(1,len(symbols)+1))
                or [t[element] for t in values]!=list(symbols)):
            raise ValueError(f"{model}: unexpected atom sequence in {values[:1]}")
    structure = text.rsplit("ATOMIC COORDINATES IN ANGSTROM",1)[1]
    atoms = rows(structure,r"^\s*\d+\s+\d+\s+[A-Z][a-z]?\s+\d+\s+")[:len(pos)]
    order(atoms,0,2)
    np.testing.assert_allclose(np.array([r[4:7] for r in atoms],float),pos,atol=1.1e-6,rtol=0)
    def analysis(start,stop):
        values = rows(text.rsplit(start,1)[1].split(stop,1)[0],r"^\s*\d+\s+[A-Z][a-z]?\s+\d+\s+")
        order(values,0,1)
        return values
    mull = analysis("Mulliken Population Analysis","# Total")
    hir = analysis("Hirshfeld Charges","Total Charge")
    content = repeat.read_text(encoding="utf-8-sig")
    if repeat.suffix.lower()==".chg":
        rr = rows(content,r"^\s*[A-Z][a-z]?\s+[-+.\d]")
        if [v[0] for v in rr]!=list(symbols):
            raise ValueError(f"{model}: check charge file element sequence")
        np.testing.assert_allclose(np.array([r[1:4] for r in rr],float),pos,atol=1.e-6,rtol=0)
        rq = [v[4] for v in rr]
    else:
        rr = rows(content,r"^\s*RESP\s+\d+\s+")
        order(rr,1,2)
        rq = [v[3] for v in rr]
    result = dict(mulliken_charge=np.array([x[5] for x in mull],float),
                  hirshfeld_charge=np.array([x[7] for x in hir],float),
                  hirshfeld_spin=np.array([x[6] for x in hir],float),
                  repeat_charge=np.array(rq,float))
    if not np.isfinite(np.column_stack(list(result.values()))).all():
        raise ValueError(f"{model}: nonfinite charge")
    return result


GEOMETRY = [
    "mean_normalized_bond_length", "sd_normalized_bond_length",
    "bond_angle_mean_deg", "bond_angle_sd_deg", "local_pyramidal_height_A",
    "mean_neighbor_coordination", "n_second_neighbors", "shortest_site_ring",
]
ELECTRONIC = [
    "hirshfeld_neighbor_mean_e", "hirshfeld_neighbor_sd_e",
    "repeat_neighbor_mean_e", "repeat_neighbor_sd_e",
    "hirshfeld_site_abs_spin", "hirshfeld_neighbor_mean_abs_spin",
]


def min_image(xyz, cell, periodic):
    fractional = (xyz[None, :, :] - xyz[:, None, :]) @ np.linalg.inv(cell)
    fractional[..., periodic] -= np.rint(fractional[..., periodic])
    offsets = product(*[(-1, 0, 1) if p else (0,) for p in periodic])
    best = np.full_like(fractional, np.inf)
    best_length = np.full(fractional.shape[:2], np.inf)
    for offset in offsets:
        direction = (fractional + offset) @ cell
        length = np.sum(direction**2, axis=-1)
        new = length < best_length
        best[new], best_length[new] = direction[new], length[new]
    return best, np.sqrt(best_length)


def shortest_ring(adjacency, center):
    best = len(adjacency) + 1
    neighbors = adjacency[center]
    for i, start in enumerate(neighbors[:-1]):
        targets = set(neighbors[i + 1:])
        visited = {center, start}
        queue = deque([(start, 2)])
        while queue:
            current, size = queue.popleft()
            if size >= best:
                break
            if current in targets:
                best = size
                break
            for node in adjacency[current]:
                if node not in visited:
                    visited.add(node)
                    queue.append((node, size + 1))
    return best if best <= len(adjacency) else 0


def extract(symbols, xyz, cell, pbc, charges):
    direction, separation = min_image(xyz, cell, pbc)
    radii = np.array([RADII[el] for el in symbols])
    normalized = separation / (radii[:, None] + radii[None, :])
    adjacent = (normalized <= 1.20) & (separation > 0.30)
    adjacency = [list(np.flatnonzero(row)) for row in adjacent]
    count = adjacent.sum(axis=1)
    features = []
    for site, neighbors in enumerate(adjacency):
        bonds = normalized[site, neighbors]
        vectors = direction[site, neighbors]
        unit = vectors / separation[site, neighbors, None]
        cosines = (unit @ unit.T)[np.triu_indices(len(neighbors), 1)]
        angles = np.degrees(np.arccos(np.clip(cosines, -1., 1.)))
        height = 0.
        if len(neighbors) >= 3:
            centroid = vectors.mean(axis=0)
            _, _, axes = np.linalg.svd(vectors - centroid, full_matrices=False)
            height = abs(float(centroid @ axes[-1]))
        second = set().union(*(adjacency[j] for j in neighbors)) - set(neighbors) - {site}
        hir, repeat, spins = (charges[key][neighbors] for key in ("hirshfeld_charge", "repeat_charge", "hirshfeld_spin"))
        features.append([
            count[site], bonds.mean() if bonds.size else 0., bonds.std() if bonds.size else 0.,
            angles.mean() if angles.size else 0., angles.std() if angles.size else 0., height,
            count[neighbors].mean() if neighbors else 0., len(second), shortest_ring(adjacency, site),
            hir.mean() if hir.size else 0., hir.std() if hir.size else 0.,
            repeat.mean() if repeat.size else 0., repeat.std() if repeat.size else 0.,
            abs(charges["hirshfeld_spin"][site]), np.abs(spins).mean() if spins.size else 0.,
        ])
    return pd.DataFrame(features, columns=["check_coordination", *GEOMETRY, *ELECTRONIC]), separation, adjacent


def calculate(model,log,repeat):
    cell,el,xyz,axes = geometry(model,"base")
    q = read_charges(model,log,repeat)
    local,dist,adj = extract(el,xyz,cell,[a in axes for a in "XYZ"],q)
    np.fill_diagonal(dist,np.inf)
    neighbors = ["+".join(sorted(el[mask])) for mask in adj]
    frame = pd.DataFrame(dict(Model=model, Atom_ID=np.arange(1,len(el)+1), Element=el,
                              Neighbors=neighbors, coordination_number=adj.sum(axis=1),
                              height_from_C_plane_A=np.abs(xyz[:,2]-np.median(xyz[el=="C",2])), **q))
    frame["Site"] = model + "_" + frame.Element + frame.Atom_ID.astype(str).str.zfill(3)
    for symbol in "BNPSFO":
        mask = el==symbol
        sub = dist[:,mask]
        near = sub.min(axis=1) if mask.any() else np.full(len(el),np.inf)
        frame["exp_MIC_"+symbol] = np.exp(-near/2.)
        frame["within_3A_"+symbol] = (sub<=3.).sum(axis=1)
        if symbol in "BNSO":
            frame["center_"+symbol] = mask.astype(int)
        if symbol!="F":
            frame["bonded_"+symbol] = adj[:,mask].sum(axis=1)
    oxygen_ok = (el!="O") | frame.Neighbors.str.fullmatch(r"[BNPSF](?:\+[BNPSF])*")
    frame["Candidate"] = frame.Element.isin(list("CBNOS")) & (adj[:,el=="H"].sum(axis=1)==0) & oxygen_ok
    return pd.concat([frame,local.drop(columns="check_coordination")],axis=1)


def charge_files(rec,folder):
    base = rec.Base
    if folder is None:
        prefix = ROOT/"intermediate/charge"/base
        return prefix.with_suffix(".out.txt"),prefix.with_suffix(".chg" if rec.repeat_xy>1 else ".resp")
    options = [folder/(base+".out"),folder/(base+"WF.out"),folder/(base+"_charge.out")]
    charges = [folder/(base+suffix) for suffix in (".chg",".resp","-RESP_CHARGES.resp",
               "resp-RESP_CHARGES.resp","_charge-RESP_CHARGES.resp","5-RESP_CHARGES.resp")]
    def unique(paths):
        found = [p for p in paths if p.exists()]
        if len(found)!=1:
            raise ValueError(f"Provide exactly one file for {base} among {paths}. Found {found}")
        return found[0]
    return unique(options),unique(charges)
