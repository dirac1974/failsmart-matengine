"""Build data/positive_controls_cache.json from the keyless public Materials Project release.

Materials Project publishes its built collections in the public bucket `materialsproject-build`
(AWS Open Data, no account or key). This script downloads three parquet files once, picks the
entries listed in data/positive_controls.csv (or --ids), and turns them into records with the
same helper the pipeline uses, so the records have the shape of data/mp_live_candidates_cache.json.

    python scripts/build_positive_controls_cache.py --download-dir <empty folder>
    python scripts/build_positive_controls_cache.py --download-dir <folder> --check-candidate-cache

The second form writes nothing: it rebuilds the records of the committed candidate cache from the
public release and lists every difference, which tests both the source and the helper.

Needs pyarrow and tzdata (not dependencies of the package): pip install pyarrow tzdata
The summary file is about 415 MB.
"""

from __future__ import annotations

import argparse
import csv
import json
import re
import sys
import urllib.request
from pathlib import Path
from types import SimpleNamespace
from typing import Any, Dict, List, Optional

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from pymatgen.core import Structure  # noqa: E402

from failsmart_matengine.mp_live_discovery import (  # noqa: E402
    MP_SUMMARY_FIELDS,
    _dielectric_from_mp_doc,
    _elasticity_from_mp_doc,
    mp_docs_to_records_by_id,
)

BUCKET = "https://materialsproject-build.s3.amazonaws.com"
RELEASE = "2026-09-28"
CONTROLS_CSV = ROOT / "data" / "positive_controls.csv"
OUT = ROOT / "data" / "positive_controls_cache.json"
SOURCE_OUT = ROOT / "data" / "positive_controls_cache_source.json"


def to_letter_id(mp_id: str) -> str:
    """The release writes the number of an id in base 26 (a = 0), padded to 8 letters."""
    n = int(mp_id.split("-")[1])
    letters = ""
    while n:
        n, r = divmod(n, 26)
        letters = chr(ord("a") + r) + letters
    return "mp-" + letters.rjust(8, "a")


def download(collection: str, folder: Path) -> Path:
    target = folder / f"{collection}.parquet"
    if target.exists():
        return target
    prefix = f"collections/{collection}/version={RELEASE}/"
    with urllib.request.urlopen(f"{BUCKET}/?list-type=2&prefix={prefix}", timeout=60) as r:
        keys = re.findall(r"<Key>([^<]+\.parquet)</Key>", r.read().decode("utf-8"))
    if len(keys) != 1:
        raise RuntimeError(f"expected one parquet file under {prefix}, found {keys}")
    part = target.with_suffix(".part")
    urllib.request.urlretrieve(f"{BUCKET}/{keys[0]}", part)
    part.rename(target)
    return target


def read_rows(path: Path, columns: List[str], ids: List[str]) -> Dict[str, Dict[str, Any]]:
    import pyarrow.parquet as pq

    back = {to_letter_id(i): i for i in ids}
    table = pq.read_table(path, columns=columns, filters=[("material_id", "in", list(back))])
    rows = {}
    for row in table.to_pylist(maps_as_pydicts="strict"):
        mid = back[row["material_id"]]
        if mid in rows:
            raise RuntimeError(f"{path.name}: two rows for {mid}")
        rows[mid] = {**row, "material_id": mid}
    return rows


def _ns(value: Optional[Dict[str, Any]]) -> Optional[SimpleNamespace]:
    return None if value is None else SimpleNamespace(**value)


def fetch_public_records(ids: List[str], folder: Path) -> List[Dict[str, Any]]:
    summary = read_rows(download("summary", folder), MP_SUMMARY_FIELDS, ids)
    diel = read_rows(download("dielectric", folder), ["material_id", "electronic", "total"], ids)
    elas = read_rows(download("elasticity", folder), ["material_id", "bulk_modulus", "shear_modulus"], ids)
    docs = {}
    for mid, row in summary.items():
        st = row["structure"]
        # the parquet schema gives every site every property column; drop the empty ones
        st["properties"] = {}
        for site in st["sites"]:
            site["properties"] = {}
            site["species"] = [{"element": s["element"], "occu": s["occu"]} for s in site["species"]]
        docs[mid] = SimpleNamespace(**{**row, "structure": Structure.from_dict(st), "symmetry": _ns(row["symmetry"])})
    # this source has the full tensors, which is what the helper's formula expects
    diel_map = {m: _dielectric_from_mp_doc(SimpleNamespace(e_electronic=r["electronic"], e_total=r["total"]))
                for m, r in diel.items()}
    elas_map = {m: _elasticity_from_mp_doc(SimpleNamespace(bulk_modulus=_ns(r["bulk_modulus"]),
                                                          shear_modulus=_ns(r["shear_modulus"])))
                for m, r in elas.items()}
    return mp_docs_to_records_by_id(ids, docs, diel_map, elas_map)


def check_candidate_cache(folder: Path) -> int:
    cached = json.loads((ROOT / "data" / "mp_live_candidates_cache.json").read_text(encoding="utf-8"))
    import pyarrow.parquet as pq

    ids = [r["mp_id"] for r in cached]
    path = download("summary", folder)
    present = {row["material_id"] for row in pq.read_table(
        path, columns=["material_id"], filters=[("material_id", "in", [to_letter_id(i) for i in ids])]).to_pylist()}
    missing = [i for i in ids if to_letter_id(i) not in present]
    ids = [i for i in ids if i not in missing]
    by_id = {r["mp_id"]: r for r in cached}
    differing: Dict[str, List[str]] = {}
    for rec in fetch_public_records(ids, folder):
        old = by_id[rec["mp_id"]]
        for key in old:
            if key == "structure_dict":
                a, b = Structure.from_dict(old[key]), Structure.from_dict(rec[key])
                same = len(a) == len(b) and a.lattice == b.lattice and a.species == b.species and (
                    abs(a.cart_coords - b.cart_coords).max() < 1e-4)
            else:
                same = old[key] == rec[key]
            if not same:
                differing.setdefault(key, []).append(rec["mp_id"])
                if key != "structure_dict":
                    print(f"  {rec['mp_id']} {key}: cache {old[key]} public {rec[key]}")
    print(json.dumps({"compared": len(ids), "missing_from_release": missing,
                      "differing_ids_by_field": differing}, indent=2))
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--download-dir", type=Path, required=True)
    ap.add_argument("--ids", nargs="*", help="default: the ids in data/positive_controls.csv")
    ap.add_argument("--check-candidate-cache", action="store_true")
    args = ap.parse_args()
    args.download_dir.mkdir(parents=True, exist_ok=True)
    if args.check_candidate_cache:
        return check_candidate_cache(args.download_dir)
    ids = args.ids
    if not ids:
        with CONTROLS_CSV.open(encoding="utf-8", newline="") as f:
            ids = [r["mp_id"] for r in csv.DictReader(f)]
    records = fetch_public_records(ids, args.download_dir)
    OUT.write_text(json.dumps(records, indent=2) + "\n", encoding="utf-8")
    null_fields = {k: [r["mp_id"] for r in records if r[k] is None] for k in records[0]}
    SOURCE_OUT.write_text(json.dumps({
        "source": f"{BUCKET}/collections/{{summary,dielectric,elasticity}}/version={RELEASE}/",
        "release": RELEASE,
        "access": "public AWS Open Data bucket, no key",
        "license": "each row of the release carries builder_meta.license; see license_values",
        "license_values": license_values(ids, args.download_dir),
        "null_fields": {k: v for k, v in null_fields.items() if v},
        "null_note": "null means the public release has no dielectric or elastic entry for that id, "
                     "or its values fail the helper's sanity limits",
        "provenance": "MP_DFT",
    }, indent=2) + "\n", encoding="utf-8")
    print(f"wrote {len(records)} records to {OUT}")
    return 0


def license_values(ids: List[str], folder: Path) -> List[str]:
    rows = read_rows(download("summary", folder), ["material_id", "builder_meta"], ids)
    return sorted({str((r["builder_meta"] or {}).get("license")) for r in rows.values()})


if __name__ == "__main__":
    raise SystemExit(main())
