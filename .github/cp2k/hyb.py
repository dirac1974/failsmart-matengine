"""Hybrid shift of the gap: the same supercell at gamma with PBE and with HSE06 (ADMM). python hyb.py ID OUT [minlen]"""
import sys, json
from pathlib import Path
import numpy as np
from cp2k_defects import text
Q = dict(Ba=10,Sn=4,Se=6,S=6,Sb=5,Bi=5,Cu=11,Ag=11,Sr=10,Ca=10,Zr=12,Zn=12,Ga=13,Ge=4,Pb=4,I=7,Br=7,Cl=7,O=6,Fe=16,Al=3,Mg=10,In=13,Si=4,Cd=12)
def cells(eid, minlen):
    from failsmart_matengine import dft_slice as d
    s = d.standard_primitive(d.load_structure(eid)); L = np.array(s["lattice"]); perp = 1 / np.linalg.norm(np.linalg.inv(L), axis=0)
    r = tuple(int(np.ceil(minlen / x - 0.02)) for x in perp)
    return s, r, L * np.array(r)[:, None], [(x[0], (np.array(x[1:]) + [i, j, k]) / r) for i in range(r[0]) for j in range(r[1]) for k in range(r[2]) for x in s["sites"]]
if __name__ == "__main__":
    case, out = sys.argv[1], Path(sys.argv[2]); m = float(sys.argv[3]) if len(sys.argv) > 3 else 10.0
    # A case is an id, optionally followed by the auxiliary basis and the integral threshold: mp-2231_dz_1e-5
    eid, aux, thr = (case.split("_") + ["dzp", "1e-5"][len(case.split("_")) - 1:])[:3]; out.mkdir(exist_ok=True, parents=True)
    q = 0
    if case.startswith("rx-"):   # relaxed defect cell: rx-V_Se1_q+2
        g = json.loads((Path(__file__).parent / "relaxed.json").read_text())[case[3:]]; aux, thr, q = "dzp", "1e-5", g["charge"]
        s, r, L, a = {"formula": "defect cell"}, (2, 2, 1), np.array(g["lattice"]), [(x[0], np.array(x[1:])) for x in g["sites"]]
    else: s, r, L, a = cells(eid, m)
    cut = 600 if {"O","Cu","Zn","Ag","Ga","Fe","In"} & {x[0] for x in a} else 400
    for h in (0, 1):
        n = f"{case}_{'hse' if h else 'pbe'}"
        t = text(L, a, n, basis="TZVP", val=Q, charge=q, cube=case.startswith('rx-'), hse=bool(h), aux=aux, schwarz=float(thr), initp=True, cutoff=cut, restart=f"{case}_pbe-RESTART.wfn" if h else None)
        t = t.replace("EPS_DEFAULT 1.0E-11", "EPS_DEFAULT 1.0E-12"); (out / f"{n}.inp").write_text(t, newline="\n")
    print(case, s["formula"], r, len(a), "atoms", "electrons", sum(Q[x[0]] for x in a), "perp", np.round(1 / np.linalg.norm(np.linalg.inv(L), axis=0), 1))
