"""Can native defects explain the absorption below the gap of Ba2SnSe4? Reads the stored CP2K hybrid runs.

    python scripts/ba2snse4_tail.py

For each neutral defect: how far below the gap of the perfect cell its first possible absorption lies. This is a
difference of orbital energies with the atoms held still, in one 112-atom cell, without the attraction between
electron and hole. It says where absorption can start, not how strong it is.
"""
import re
import zipfile
from pathlib import Path

ZIP = Path(__file__).resolve().parents[1] / "data" / "ba2snse4_defect_runs.zip"


def orbital_gaps(level: str = "hse") -> dict:
    out = {}
    with zipfile.ZipFile(ZIP) as z:
        for name in z.namelist():
            m = re.fullmatch(rf"rx-(bulk|\w+_q0)_{level}/rx-\1_{level}\.out", name)
            if not m:
                continue
            text = z.read(name).decode("utf-8", "replace")
            gap = re.findall(r"HOMO - LUMO gap \[eV\] :\s+([\d.]+)", text)
            if "SCF run converged" in text and gap:
                out[m[1].removesuffix("_q0")] = float(gap[-1])
    return out


def shifts(level: str = "hse") -> dict:
    """eV below the bulk gap; negative means above it."""
    g = orbital_gaps(level)
    return {k: round(g["bulk"] - v, 2) for k, v in sorted(g.items(), key=lambda x: -x[1]) if k != "bulk"}


if __name__ == "__main__":
    a, b = shifts("hse"), shifts("pbe")
    print("first absorption below the bulk gap, eV (hybrid, PBE)")
    for k in a:
        print(f"  {k:8s} {a[k]:5.2f} {b.get(k, float('nan')):5.2f}")
