"""Defect, bulk, dielectric and competing-phase cases. python cases.py CASE OUTDIR [basis sn]   (case names below)"""
import json, re, sys, zlib
from pathlib import Path
import numpy as np
from cp2k_defects import bulk, text

SITE = {"Ba1": 0, "Ba2": 4, "Sn1": 8, "Se1": 12, "Se2": 16, "Se3": 20, "Se4": 24}
HERE = Path(__file__).resolve().parent

def voids(L, atoms, n=6):
    """Largest holes of the crystal: grid points far from every atom, distances scaled by ionic size."""
    R = {"Ba": 1.4, "Sn": 0.7, "Se": 1.9}
    g = np.stack(np.meshgrid(*[np.arange(0, 1, 1 / m) for m in (72, 78, 50)], indexing="ij"), -1).reshape(-1, 3)
    p = np.array([a[1] for a in atoms]); r = np.array([R[a[0]] for a in atoms])
    best = np.full(len(g), 99.0)
    for q, rr in zip(p, r):
        d = g - q; d -= np.round(d)
        best = np.minimum(best, np.linalg.norm(d @ L, axis=1) - rr)
    out = []
    for i in np.argsort(-best):
        env = sorted(np.linalg.norm(((g[i] - p + .5) % 1 - .5) @ L, axis=1))[:10]
        if all(np.abs(np.array(env) - e).max() > 0.25 for _, _, e in out):
            out.append((g[i], best[i], env))
        if len(out) == n: break
    return out

def build(case, reps=(2, 2, 1)):
    """Returns lattice, atoms, charge, label site (fractional) for e.g. V_Se1_q+2, Sn_Ba2_q0, Se_i1_q-2."""
    L, atoms = bulk(reps=reps)
    m = re.fullmatch(r"([A-Z][a-z]?)_([A-Za-z]+\d)_q([+-]?\d)", case)
    new, site, q = m[1], m[2], int(m[3])
    if site.startswith("i"):
        L0, a0 = bulk(reps=(1, 1, 1))
        v = voids(L0, a0)[int(site[1:]) - 1][0] / np.array(reps)
        atoms = atoms + [(new, v)]; c = v
    else:
        i = SITE[site]; c = atoms[i][1]
        atoms = [a for j, a in enumerate(atoms) if j != i] + ([] if new == "V" else [(new, c)])
    # A small fixed random shift near the defect lets the structure break symmetry.
    rng = np.random.default_rng(zlib.crc32(case.split("_q")[0].encode())); iL = np.linalg.inv(L); out = []
    for e, p in atoms:
        d = p - c; d -= np.round(d)
        out.append((e, p + rng.normal(0, 0.04, 3) @ iL if np.linalg.norm(d @ L) < 4.5 else p))
    return L, out, q, c

def phase(mpid, minlen=11.0):
    s = json.loads((HERE / "phases.json").read_text())[mpid]
    L = np.array(s["lattice"]); perp = 1 / np.linalg.norm(np.linalg.inv(L), axis=0)
    reps = tuple(int(np.ceil(minlen / x - 0.02)) for x in perp)
    at = [(x[0], (np.array(x[1:]) + [i, j, k]) / reps) for i in range(reps[0]) for j in range(reps[1]) for k in range(reps[2]) for x in s["sites"]]
    return L * np.array(reps)[:, None], at, s

def write(case, out, basis="TZVP", sn="q14", **kw):
    out = Path(out); out.mkdir(parents=True, exist_ok=True)
    kw = dict(basis=basis, sn=sn, **kw)
    small = re.match(r"s(\d)(\d)(\d)_", case); reps = tuple(map(int, small.groups())) if small else (2, 2, 1); core = case[5:] if small else case
    if case.startswith("mp-"):
        L, a, s = phase(case, 9.0 if case == "mp-1196224" else 11.0)
        metal = s["formula"] in ("Ba", "Sn")
        t = text(L, a, case, run="GEO_OPT", solver="SMEAR" if metal else "OT", **kw)
    elif core == "bulk":
        L, a = bulk(reps=reps); t = text(L, a, case, run="GEO_OPT", cube=True, **kw)
    elif case.startswith("field"):
        L, a = bulk(); t = text(L, a, case, run="GEO_OPT", **kw)
        ax = ["1 0 0", "0 1 0", "0 0 1"]["xyz".index(case[-1])]
        t = t.replace("  &SCF\n", f"  &PERIODIC_EFIELD\n   INTENSITY 0.0010\n   POLARISATION {ax}\n  &END\n  &SCF\n", 1)
        t = t.replace("  &PRINT\n", "  &PRINT\n   &MOMENTS\n    PERIODIC .TRUE.\n    REFERENCE ZERO\n   &END\n", 1)
    else:
        L, a, q, c = build(core, reps); t = text(L, a, case, run="GEO_OPT", charge=q, cube=True, **kw)
        (out / f"{case}.json").write_text(json.dumps({"case": case, "charge": q, "site_frac": list(map(float, c))}))
    (out / f"{case}.inp").write_text(t, newline="\n")
    print(case, len(a), "atoms", L.diagonal().round(1))

if __name__ == "__main__":
    if sys.argv[1] == "voids":
        L, a = bulk(reps=(1, 1, 1))
        for v, b, e in voids(L, a): print(v.round(3), round(b, 2), np.round(e, 2))
    else: write(sys.argv[1], sys.argv[2], *sys.argv[3:5])
