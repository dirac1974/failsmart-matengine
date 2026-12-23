"""Native defects of Ba2SnSe4 from the CP2K runs in data/ba2snse4_defect_runs.zip.

    python scripts/ba2snse4_defects.py                 recompute data/ba2snse4_defects.json from the zip and print it
    python scripts/ba2snse4_defects.py --pack FOLDER.. build the zip from run folders first

Formation energies are PBE. Charge levels are also given with the hybrid functional where both charge states were run.
"""
import argparse
import io
import json
import re
import sys
import zipfile
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from failsmart_matengine import cp2k_slice as c  # noqa: E402

ZIP, OUT = ROOT / "data" / "ba2snse4_defect_runs.zip", c.DEFECTS_JSON
MASSES = {"electron_mass": 0.27, "hole_mass": 0.72}   # PBEsol, docs/BA2SNSE4.md
GROWTH_K = 900.0                                      # ASSUMED temperature at which the defects freeze in
CASE = re.compile(r"([A-Z][a-z]?_[A-Za-z]+\d)_q([+-]?\d)")


def cube_number(name: str) -> tuple:
    return tuple(int(x) for x in re.findall(r"\d+", name.rsplit("v_hartree", 1)[1]))


def pack(folders: list) -> None:
    """Keep the best output of each case: converged first, then the longest."""
    rank = {"CONVERGED": 2, "STOPPED_FLAT": 1, "INCOMPLETE": 0}
    best: dict = {}
    for f in folders:
        for p in sorted(Path(f).rglob("*.out")):
            if not p.with_suffix(".inp").exists():
                continue
            r = c.read_output(p.read_text(encoding="utf-8", errors="replace"), p.with_suffix(".inp").read_text(encoding="utf-8"))
            key = (rank[r["status"]], r["steps"])
            if r["energy_ev"] is not None and key > best.get(p.stem, ((-1, 0), None))[0]:
                best[p.stem] = (key, p)
    with zipfile.ZipFile(ZIP, "w", zipfile.ZIP_LZMA) as z:
        for case, (key, p) in sorted(best.items()):
            hybrid = case.endswith(("_pbe", "_hse"))
            if hybrid and (not case.startswith("rx-") or key[0] < 2):
                continue
            keep = [p, p.with_suffix(".inp"), p.with_suffix(".json"), p.with_name(f"{case}-pos-1.xyz")]
            cubes = sorted(p.parent.glob(f"{case}-v_hartree*.cube.gz"), key=lambda x: cube_number(x.name))
            for x in [q for q in keep if q.exists()] + (cubes[-1:] if not hybrid else []):
                name = f"{case}/potential.cube.gz" if ".cube" in x.name else f"{case}/{x.name}"
                info = zipfile.ZipInfo(name, (2026, 12, 23, 0, 0, 0))
                info.compress_type = zipfile.ZIP_LZMA
                data = x.read_bytes()
                if x.suffix == ".xyz":   # the last geometry only
                    lines = data.splitlines(keepends=True)
                    data = b"".join(lines[-int(lines[0]) - 2:])
                if x.suffix in (".out", ".inp"):   # paths and names of the machine are not published
                    data = re.sub(rb"(PROGRAM [A-Z]+ (?:ON|BY|IN) +)\S.*", rb"\1(removed)", data)
                    data = re.sub(rb"[A-Z]:[/\\][^\s]*", b"(local path)", data)
                z.writestr(info, data)
    print(f"{ZIP.name}: {ZIP.stat().st_size / 1e6:.1f} MB, {len(best)} cases seen")


def load() -> tuple:
    runs, extra = {}, {}
    with zipfile.ZipFile(ZIP) as z:
        names = set(z.namelist())
        for n in sorted(names):
            if n.endswith(".out"):
                case = n.split("/")[0]
                text = z.read(n).decode("utf-8", "replace")
                inp = z.read(n[:-4] + ".inp").decode()
                runs[case] = {**c.read_output(text, inp), "input": inp}
                e = {"text": text}
                if f"{case}/potential.cube.gz" in names:
                    tmp = io.BytesIO(z.read(f"{case}/potential.cube.gz"))
                    e["cube"] = tmp
                if f"{case}/{case}.json" in names:
                    e["site"] = json.loads(z.read(f"{case}/{case}.json"))["site_frac"]
                if f"{case}/{case}-pos-1.xyz" in names:
                    e["xyz"] = z.read(f"{case}/{case}-pos-1.xyz").decode()
                extra[case] = e
    return runs, extra


def read_cube_bytes(buf: io.BytesIO) -> tuple:
    import gzip
    import tempfile

    with tempfile.TemporaryDirectory() as d:
        p = Path(d) / "x.cube"
        p.write_bytes(gzip.decompress(buf.getvalue()))
        return c.read_cube(p)


def lattice_of(inp: str) -> np.ndarray:
    return np.array([[float(x) for x in re.search(rf"^   {v} (.*)$", inp, re.M)[1].split()] for v in "ABC"])


def geometry(run: dict, xyz: str) -> dict:
    lines = xyz.splitlines()
    n = int(lines[0])
    lat = lattice_of(run["input"])
    rows = [x.split() for x in lines[-n:]]
    frac = np.array([[float(y) for y in r[1:4]] for r in rows]) @ np.linalg.inv(lat) % 1.0
    return {"charge": run["charge"], "lattice": lat.tolist(), "sites": [[r[0], *np.round(f, 8).tolist()] for r, f in zip(rows, frac)]}


def analyse() -> dict:
    runs, extra = load()
    ok = {k: r for k, r in runs.items() if r["status"] != "INCOMPLETE"}
    bulk = ok["bulk"]
    cell = lattice_of(bulk["input"]) / c.BOHR

    cols = [c.dielectric_column(extra[f"field{a}"]["text"], cell) for a in "xyz"]
    eps = np.eye(3) + np.array([x[1] for x in cols]).T
    eps = (eps + eps.T) / 2
    eps_inf = np.eye(3) + np.array([x[0] for x in cols]).T

    # Competing phases and the range of chemical potentials
    info = json.loads(c.PHASES_JSON.read_text(encoding="utf-8"))
    phases = {k: r for k, r in ok.items() if k.startswith("mp-")}
    element = {info[k]["formula"]: r["energy_ev"] / sum(r["composition"].values()) for k, r in phases.items() if info[k]["formula"] in c.CHAIN}
    host = c.formation_energy(bulk["energy_ev"], bulk["composition"], element)
    comp = {}
    for k, r in phases.items():
        if info[k]["formula"] not in c.CHAIN:
            red, h = c.formation_energy(r["energy_ev"], r["composition"], element)
            comp[k] = {"formula": info[k]["formula"], "composition": red, "formation_ev": round(h, 4),
                       "database_ev": round(info[k]["ef"] * sum(red.values()), 4), "status": r["status"]}
    vertices = c.stability_vertices(host, [(f"{v['formula']} {k}", v["composition"], v["formation_ev"]) for k, v in comp.items()])

    # Defects
    vbm, gap = bulk["highest_occupied_ev"], bulk["gap_ev"]
    bulk_cube = read_cube_bytes(extra["bulk"]["cube"])
    rows, bounds = {}, {}
    for k, r in runs.items():
        m = CASE.fullmatch(k)
        if not m or (r["charge"] and "cube" not in extra[k]) or (k not in ok and r["steps"] < 15):   # no potential, no alignment
            continue
        q = r["charge"]
        dn = {e: r["composition"].get(e, 0) - bulk["composition"][e] for e in c.CHAIN}
        offset, spread = c.potential_offset(bulk_cube, read_cube_bytes(extra[k]["cube"]), extra[k]["site"], eps, q) if "cube" in extra[k] else (0.0, 0.0)
        image = c.lattice_correction(cell, eps, q)
        (rows if k in ok else bounds)[k] = {
            "defect": m[1], "charge": q, "added_atoms": {e: n for e, n in dn.items() if n},
            "energy_at_vbm_ev": round(r["energy_ev"] - bulk["energy_ev"] - sum(n * element[e] for e, n in dn.items()) + q * vbm + image + q * offset, 4),
            "image_correction_ev": round(image, 4), "potential_offset_ev": round(offset, 4), "offset_spread_ev": round(spread, 4),
            "status": r["status"], "steps": r["steps"]}

    def formation(k: str, mu: dict, level: float) -> float:
        r = rows[k]
        return r["energy_at_vbm_ev"] - sum(n * mu[e] for e, n in r["added_atoms"].items()) + r["charge"] * level

    # Charge levels between the charge states that were run
    levels = {}
    for d in sorted({r["defect"] for r in rows.values()}):
        states = sorted((r["charge"], r["energy_at_vbm_ev"]) for r in rows.values() if r["defect"] == d)
        levels[d] = {f"{a[0]:+d}/{b[0]:+d}": round((a[1] - b[1]) / (b[0] - a[0]), 3) for i, a in enumerate(states) for b in states[i + 1:]}

    # Hybrid: levels only, so no chemical potential is needed
    hybrid = {}
    h = {k[3:-4]: r for k, r in ok.items() if k.startswith("rx-") and k.endswith("_hse")}
    p4 = {k[3:-4]: r for k, r in ok.items() if k.startswith("rx-") and k.endswith("_pbe")}
    if "bulk" in h:
        hv = h["bulk"]["highest_occupied_ev"]
        hybrid = {"gap_ev": h["bulk"]["gap_ev"], "pbe_gap_same_geometry_ev": p4["bulk"]["gap_ev"], "vbm_shift_ev": round(hv - p4["bulk"]["highest_occupied_ev"], 4), "levels": {}}
        for d in sorted({CASE.fullmatch(k)[1] for k in h if k != "bulk"}):
            st = {h[k]["charge"]: k for k in h if k != "bulk" and CASE.fullmatch(k)[1] == d}
            for a in sorted(st):
                for b in sorted(st):
                    if a < b:
                        e = {q: h[st[q]]["energy_ev"] + rows[st[q]]["image_correction_ev"] + q * (rows[st[q]]["potential_offset_ev"] + hv) for q in (a, b)}
                        hybrid["levels"][f"{d} {a:+d}/{b:+d}"] = round((e[a] - e[b]) / (b - a), 3)

    # Charge balance at each corner
    density = 4 / (abs(np.linalg.det(cell)) / 4 * (c.BOHR * 1e-8) ** 3)   # four equivalent positions per 28-atom cell
    names = {r["defect"]: density for r in rows.values()}
    corners = []
    for v in vertices:
        def energies(level: float, mu: dict = v["mu_ev"]) -> dict:
            return {(rows[k]["defect"], rows[k]["charge"]): formation(k, mu, level) for k in rows}

        s = c.neutral_fermi_level(energies, names, gap, GROWTH_K, **MASSES)
        low = sorted(((formation(k, v["mu_ev"], s["fermi_ev"]), k) for k in rows))
        wide = {}
        if hybrid:   # same defect energies, band edges moved to those of the hybrid functional
            shift = hybrid["vbm_shift_ev"]
            w = c.neutral_fermi_level(lambda level: energies(level + shift), names, hybrid["gap_ev"], GROWTH_K, **MASSES)
            wide = {"hybrid_edges": {"fermi_ev": round(w["fermi_ev"], 3), "holes_cm3": float(f"{w['holes']:.2g}"), "electrons_cm3": float(f"{w['electrons']:.2g}"),
                                     "concentration_cm3": {f"{x} q{y:+d}": float(f"{n:.2g}") for (x, y), n in sorted(w["defects"].items(), key=lambda z: -z[1])[:8]}}}
        corners.append({**v, **wide, "fermi_ev": round(s["fermi_ev"], 3), "holes_cm3": float(f"{s['holes']:.2g}"), "electrons_cm3": float(f"{s['electrons']:.2g}"),
                        "lowest": [[k, round(e, 3)] for e, k in low[:12]],
                        "concentration_cm3": {f"{a} q{b:+d}": float(f"{n:.2g}") for (a, b), n in sorted(s["defects"].items(), key=lambda x: -x[1])[:8]}})

    # The same vacancy in a cell of half the size
    size = {}
    if "s211_bulk" in ok:
        small = lattice_of(ok["s211_bulk"]["input"]) / c.BOHR
        sb, sbc = ok["s211_bulk"], read_cube_bytes(extra["s211_bulk"]["cube"])
        for k, r in ok.items():
            if k.startswith("s211_") and k != "s211_bulk" and k[5:] in rows:
                q = r["charge"]
                off, _ = c.potential_offset(sbc, read_cube_bytes(extra[k]["cube"]), extra[k]["site"], eps, q)
                raw = r["energy_ev"] - sb["energy_ev"] + element["Se"] + q * sb["highest_occupied_ev"]
                size[k[5:]] = {"small_cell_ev": round(raw + c.lattice_correction(small, eps, q) + q * off, 3), "small_cell_uncorrected_ev": round(raw, 3),
                               "large_cell_ev": round(rows[k[5:]]["energy_at_vbm_ev"], 3)}

    return {
        "note": "COMPUTED_HERE with CP2K 2026.2: PBE, triple-zeta basis, 112-atom cell at the lattice constants of mp-1192595, atoms relaxed. "
                "Energies in eV. upper_bounds_not_relaxed: runs cut off by the time limit, whose energy was still falling; not used for the balance. energy_at_vbm_ev: formation energy with the elements as reservoirs and the Fermi level at the valence band edge.",
        "gap_pbe_ev": gap, "dielectric_static": np.round(eps, 2).tolist(), "dielectric_electronic": np.round(eps_inf, 2).tolist(),
        "host_formation_ev": round(host[1], 4), "competing_phases": comp, "growth_temperature_k": GROWTH_K,
        "corners": corners, "defects": rows, "levels_pbe_ev": levels, "hybrid": hybrid, "cell_size_test": size,
        "upper_bounds_not_relaxed": bounds, "no_potential": sorted(k for k, r in runs.items() if CASE.fullmatch(k) and r["charge"] and "cube" not in extra[k]),
        "incomplete": sorted(k for k in runs if runs[k]["status"] == "INCOMPLETE"),
        "relaxed": {k: geometry(runs[k], extra[k]["xyz"]) for k in ["bulk", *sorted(rows)] if "xyz" in extra[k]}}


def table(r: dict) -> str:
    """The defect table of docs/BA2SNSE4.md: lowest formation energy at the balanced Fermi level, over the corners."""
    out = ["| Defect | Formation energy (eV) | Main charge | Levels above the valence band, PBE (eV) | Same, hybrid (eV) |", "|---|---|---|---|---|"]
    found = {}
    for d in sorted({x["defect"] for x in r["defects"].values()}):
        best = []
        for v in r["corners"]:
            level = v["hybrid_edges"]["fermi_ev"] + r["hybrid"]["vbm_shift_ev"]
            best.append(min((x["energy_at_vbm_ev"] - sum(n * v["mu_ev"][e] for e, n in x["added_atoms"].items()) + x["charge"] * level, x["charge"])
                            for x in r["defects"].values() if x["defect"] == d))
        found[d] = best
    for d, best in sorted(found.items(), key=lambda x: min(x[1])):
        hyb = [f"{k.split()[1]}: {e:.2f}" for k, e in r["hybrid"]["levels"].items() if k.split()[0] == d]
        pbe = [f"{k}: {e:.2f}" for k, e in r["levels_pbe_ev"][d].items()]
        lo, hi = min(best)[0], max(best)[0]
        out.append(f"| {d} | {lo:.2f} to {hi:.2f} | {'/'.join(f'{q:+d}' if q else '0' for q in sorted({b[1] for b in best}))} | {', '.join(pbe) or '-'} | {', '.join(hyb) or 'no result'} |")
    return "\n".join(out).replace("+0", "0")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--pack", nargs="+")
    ap.add_argument("--table", action="store_true", help="print the table of docs/BA2SNSE4.md")
    a = ap.parse_args()
    if a.pack:
        pack(a.pack)
    r = analyse()
    text = json.dumps(r, indent=1)
    OUT.write_text(re.sub(r"\[\s+([^\[\]{}]*?)\s+\]", lambda m: "[" + re.sub(r"\s+", " ", m[1]) + "]", text) + "\n", encoding="utf-8", newline="\n")
    if a.table:
        print(table(r))
        return
    print(json.dumps({k: r[k] for k in ("gap_pbe_ev", "dielectric_static", "dielectric_electronic", "levels_pbe_ev", "hybrid", "cell_size_test", "incomplete")}, indent=1))
    for v in r["corners"]:
        print(v)


if __name__ == "__main__":
    main()
