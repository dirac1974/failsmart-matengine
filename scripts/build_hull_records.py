"""Build data/mp_pbe_energy_records.json.gz and data/hull_refresh_list.json from downloaded files.

usage: python scripts/build_hull_records.py THERMO_DIR HULL_TABLE_CSV

THERMO_DIR holds Materials Project thermo records (*.json.gz, all thermo types). HULL_TABLE_CSV is the
stage-one table of the hull study; its repaired values were computed by separate code, so the refresh
list does not come from the module it checks.
"""

from __future__ import annotations

import csv
import gzip
import json
import sys
from pathlib import Path

from failsmart_matengine.hull_repair import DEFAULT_ENERGIES, DEFAULT_REFRESH_LIST, numeric_id, save_energy_records

VERSION = "2026.09.28"
ANIONS = {"O", "S", "Se", "Te", "N", "Cl", "Br", "I", "F"}


def main() -> int:
    thermo_dir, table = Path(sys.argv[1]), Path(sys.argv[2])
    records = []
    for path in sorted(thermo_dir.glob("*.json.gz")):
        for r in json.loads(gzip.decompress(path.read_bytes())):
            if r["thermo_type"] != "GGA_GGA+U":
                continue
            e = next(iter(r["entries"].values()))
            records.append({
                "id": numeric_id(r["material_id"]), "formula": r["formula_pretty"], "composition": e["composition"],
                "energy": e["energy"], "adjustments": [[a["name"], a["value"]] for a in e["adjustments"]],
                "oxidation_states": e["oxidation_states"] or {}, "run_type": e["run_type"],
                "stored_hull_mev": r["energy_above_hull"] * 1000.0,
            })
    records.sort(key=lambda r: int(r["id"].split("-")[1]))
    save_energy_records(records, DEFAULT_ENERGIES, {
        "database": "Materials Project", "version": VERSION, "license": "CC BY 4.0", "downloaded": "2026-12-23",
        "thermo_type": "GGA_GGA+U", "energy": "uncorrected, eV per cell; adjustments as stored, eV per cell",
    })
    rows = [r for r in csv.DictReader(table.open(encoding="utf-8"))
            if r["passes_other_rules"] == "True" and r["tag_made"] == "True" and len(set(r["chemsys"].split("-")) & ANIONS) >= 2]
    DEFAULT_REFRESH_LIST.write_text(json.dumps({
        "rule": "every made compound with two or more anions that passes the project's query, whatever its hull distance",
        "database_version": VERSION, "tolerance_mev": 0.1,
        "compounds": [{"mp_id": r["mp_id"], "formula": r["formula"], "database_hull_mev": float(r["stored_hull_mev"]),
                       "repaired_hull_mev": float(r["repaired_pbe_hull_mev"])} for r in rows],
    }, indent=1) + "\n", encoding="utf-8", newline="\n")
    print(f"{len(records)} energy records, {len(rows)} compounds on the refresh list")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
