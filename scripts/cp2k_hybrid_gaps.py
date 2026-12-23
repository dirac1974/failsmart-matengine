"""Hybrid gaps of larger cells: database PBE gap + (hybrid minus PBE) from one supercell in CP2K (decision D43).

    python scripts/cp2k_hybrid_gaps.py                  recompute data/cp2k_hybrid_gaps.json from data/cp2k_hybrid_runs.zip
    python scripts/cp2k_hybrid_gaps.py --pack FOLDER    build the zip from run folders first

No spin-orbit coupling. The controls and the acceptance rule were fixed before the runs.
"""
import argparse
import csv
import json
import math
import sys
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from failsmart_matengine import cp2k_slice as c  # noqa: E402

ZIP, OUT = ROOT / "data" / "cp2k_hybrid_runs.zip", ROOT / "data" / "cp2k_hybrid_gaps.json"
CONTROLS = {"mp-12181": "BaSnS2", "mp-1202711": "BaSn2S5", "mp-556291": "Ba3Sn2S7", "mp-1192595": "Ba2SnSe4", "mp-10695": "ZnS",
            "mp-4468": "CuSbS2", "mp-28711": "Sb2OS2", "mp-2231": "SnS", "mp-2242": "GeS",
            "mp-5342": "AgGaS2", "mp-1079541": "Cu2ZnSnS4", "mp-2809": "Sb2S3", "mp-1190": "ZnSe"}   # D43, D44
FIRST_NINE = list(CONTROLS)[:9]   # D43 fixed the rule for these; D44 added four. Both sets must pass.
LIMIT_EV = 0.36


def pack(folder: str) -> None:
    with zipfile.ZipFile(ZIP, "w", zipfile.ZIP_LZMA) as z:
        for p in sorted(Path(folder).glob("mp-*/*_hse.out")):
            entry = p.stem.split("_")[0]
            text = p.read_text(encoding="utf-8", errors="replace")
            if "SCREEN_ON_INITIAL_P TRUE" not in p.with_suffix(".inp").read_text(encoding="utf-8") or c.read_output(text, p.with_suffix(".inp").read_text(encoding="utf-8"))["status"] != "CONVERGED":
                continue
            for q in (p, p.with_name(p.name.replace("_hse", "_pbe"))):
                for x in (q, q.with_suffix(".inp")):
                    info = zipfile.ZipInfo(f"{entry}/{'hse' if '_hse' in x.name else 'pbe'}{x.suffix}", (2026, 12, 23, 0, 0, 0))
                    info.compress_type = zipfile.ZIP_LZMA
                    z.writestr(info, x.read_bytes())


def rmse(xs: list) -> float:
    return round(math.sqrt(sum(x * x for x in xs) / len(xs)), 3)


def analyse() -> dict:
    with (ROOT / "data" / "gap_benchmark.csv").open(encoding="utf-8") as fh:
        bench = {r["mp_id"]: r for r in csv.DictReader(fh)}
    cache = {r["mp_id"]: r for r in json.loads((ROOT / "data" / "mp_live_candidates_cache.json").read_text(encoding="utf-8"))}
    from failsmart_matengine import gap_model

    rows = {}
    with zipfile.ZipFile(ZIP) as z:
        for entry in sorted({n.split("/")[0] for n in z.namelist()}):
            r = {k: c.read_output(z.read(f"{entry}/{k}.out").decode("utf-8", "replace"), z.read(f"{entry}/{k}.inp").decode()) for k in ("pbe", "hse")}
            b, m = bench.get(entry), cache.get(entry)
            pbe = float(b["mp_pbe_gap_ev"]) if b else m["dft_pbe_band_gap_ev"]
            row = {"formula": CONTROLS.get(entry) or m["formula_pretty"], "atoms": sum(r["hse"]["composition"].values()), "database_pbe_ev": pbe,
                   "cell_pbe_ev": round(r["pbe"]["gap_ev"], 3), "cell_hybrid_ev": round(r["hse"]["gap_ev"], 3)}
            row["gap_ev"] = round(pbe + row["cell_hybrid_ev"] - row["cell_pbe_ev"], 3)
            if entry in CONTROLS:
                row["measured_ev"] = float(b["measured_gap_ev"])
                row["error_ev"] = round(row["gap_ev"] - row["measured_ev"], 3)
                row["estimate_error_ev"] = round(float(b["loocv_gap_est_ev"]) - row["measured_ev"], 3)
            else:
                row["simple_estimate_ev"] = gap_model.predict_gap(pbe, m["stoichiometry"])[0]
            rows[entry] = row
    ctrl = {k: v for k, v in rows.items() if k in CONTROLS}
    a, e = [v["error_ev"] for v in ctrl.values()], [v["estimate_error_ev"] for v in ctrl.values()]
    n = len(ctrl)
    nine = [ctrl[k] for k in FIRST_NINE if k in ctrl]
    a9, e9 = rmse([v["error_ev"] for v in nine]), rmse([v["estimate_error_ev"] for v in nine])
    return {"note": "COMPUTED_HERE with CP2K 2026.2 (screened hybrid with 25% exact exchange, gamma point of a supercell, auxiliary density matrix method), no spin-orbit coupling. "
                    "gap_ev = database PBE gap + cell_hybrid_ev - cell_pbe_ev.",
            "test": {"controls": n, "controls_planned": len(CONTROLS), "rmse_ev": rmse(a), "mean_error_ev": round(sum(a) / n, 3), "largest_error_ev": max(a, key=abs),
                     "simple_estimate_rmse_ev": rmse(e),
                     "first_nine": {"controls": len(nine), "rmse_ev": a9, "simple_estimate_rmse_ev": e9},
                     "accepted": n == len(CONTROLS) and rmse(a) < min(LIMIT_EV, rmse(e)) and a9 < min(LIMIT_EV, e9)}, "gaps": rows}


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--pack")
    a = ap.parse_args()
    if a.pack:
        pack(a.pack)
    r = analyse()
    OUT.write_text(json.dumps(r, indent=1) + "\n", encoding="utf-8", newline="\n")
    print(json.dumps(r["test"]))
    for k, v in r["gaps"].items():
        print(k, v)


if __name__ == "__main__":
    main()
