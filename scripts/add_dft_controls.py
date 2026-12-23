"""Add experimental structures (Crystallography Open Database) of benchmark compounds as run-kit controls.

python scripts/add_dft_controls.py CIF_FOLDER   (files named <COD id>.cif, from https://www.crystallography.net/cod/<id>.cif)
The list was fixed before any of these gaps was calculated (decision D41).
"""
import csv
import hashlib
import json
import sys
import warnings
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
CONTROLS = {"ZnSe": "9008857", "GeS": "2107064", "PbS": "5000087", "CuGaSe2": "1563485", "CuSbS2": "9003580",
            "AgGaSe2": "1509352", "SbSI": "1537520", "Cu2ZnSnS4": "4328658", "BiSeI": "2010577"}


def main(folder: str) -> None:
    from pymatgen.core import Composition
    from pymatgen.io.cif import CifParser
    from pymatgen.symmetry.analyzer import SpacegroupAnalyzer

    warnings.simplefilter("ignore")
    with (ROOT / "data" / "gap_benchmark.csv").open(encoding="utf-8") as fh:
        bench = {r["formula"]: r for r in csv.DictReader(fh)}
    path = ROOT / "data" / "dft_control_structures.json"
    data = json.loads(path.read_text(encoding="utf-8"))
    for formula, cod in CONTROLS.items():
        raw = (Path(folder) / f"{cod}.cif").read_bytes()
        parser = CifParser.from_str(raw.decode("utf-8", "replace"))
        s = parser.parse_structures(primitive=True)[0]
        sg = SpacegroupAnalyzer(s, 0.01).get_space_group_symbol()
        doi = next(iter(parser.as_dict().values())).get("_journal_paper_doi")
        want = bench[formula]
        print(formula, cod, sg, "benchmark", want["space_group"], len(s), "atoms", "ordered" if s.is_ordered else "DISORDERED")
        assert s.is_ordered and s.composition.reduced_formula == Composition(formula).reduced_formula and sg == want["space_group"], formula
        data["structures"][want["mp_id"]] = {
            "formula": s.composition.reduced_formula, "space_group": sg, "cod_id": cod,
            "url": f"https://www.crystallography.net/cod/{cod}.cif", "doi": doi, "cif_sha256": hashlib.sha256(raw).hexdigest(),
            "provenance": "LITERATURE", "lattice": s.lattice.matrix.tolist(),
            "sites": [[x.specie.symbol, *map(float, x.frac_coords)] for x in s]}
    path.write_text(json.dumps(data, indent=1) + "\n", encoding="utf-8", newline="\n")


if __name__ == "__main__":
    main(sys.argv[1])
