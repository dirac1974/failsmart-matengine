"""Rebuild data/negative_synthesis_priors.json from the published recipe dataset (task F3).

Source: Lee et al., Sci. Data 12, 1969 (2025), figshare doi:10.6084/m9.figshare.30423274, version 1,
file SS_rxns_80806.json.gz (CC BY 4.0). Download it from https://ndownloader.figshare.com/files/58973674
and run, from the repository root:

    python scripts/build_negative_synthesis_priors.py <path to SS_rxns_80806.json.gz>

What it writes
- data/negative_synthesis_priors.json: counts per chemical system, for every recipe whose target has
  parsed elements. The two autonomous-lab sections come from another source and are carried over unchanged.
- data/synthesis_recipes.csv.gz: one row per counted recipe (system, target, precursors, outcome,
  impurity phases, highest heating temperature, DOI).

Reading the counts
- "pure" means that no impurity was reported, not that purity was shown.
- Recipes were extracted from papers by a language model and contain extraction errors.
- Temperatures belong to the paper, not to the single recipe (the source field is `conditions_forDOI`).

Why the earlier file held 34,639 recipes: it kept a system only if all its elements were in a list of 21,
or if it had two or more of them AND at least one impure recipe. Systems with only clean recipes were
dropped because of their outcome, which raised the apparent impurity rate. This script drops nothing by outcome.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import io
import itertools
import json
import statistics
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any, Dict, List, Optional

ROOT = Path(__file__).resolve().parents[1]
PRIORS = ROOT / "data" / "negative_synthesis_priors.json"
RECIPES = ROOT / "data" / "synthesis_recipes.csv.gz"
SOURCE_MD5 = "2cca759682be4689e7d0d3d882d12909"  # as listed by figshare

LOW_T_C = 500.0  # process ceiling for coating on soda-lime glass
# ASSUMED sanity window: values outside it are treated as extraction errors
T_MIN_C, T_MAX_C = 100.0, 3000.0
# Elements of interest for the pair table (the list the earlier file used)
PAIR_ELEMENTS = frozenset("Ag Ba Bi Br Ca Cl Cu Fe Ga I In Mg O S Sb Se Sn Sr Ti Zn Zr".split())
CHALCOGENS_HALOGENS = frozenset({"S", "Se", "Te", "Cl", "Br", "I"})
SAMPLE_SIZE = 120


def target_elements(rxn: Dict[str, Any]) -> frozenset:
    """Elements of the target's first parsed component; empty if the source could not parse it."""
    composition = rxn["target"][0].get("composition") or [{}]
    return frozenset(composition[0].get("elements") or {})


def name_of(material: Dict[str, Any]) -> str:
    return material.get("material_formula") or material.get("material_string") or "unknown"


def max_heating_temp_c(rxn: Dict[str, Any]) -> Optional[float]:
    temps = []
    for act in rxn["conditions_forDOI"]:
        if act["act_type"] != "Heating":
            continue
        for t in act["temp_values"]:
            if t["max"] is not None:
                celsius = t["max"] - 273.15 if t["units"] == "K" else t["max"]
                if T_MIN_C <= celsius <= T_MAX_C:
                    temps.append(celsius)
    return round(max(temps), 1) if temps else None


def parse(rxn: Dict[str, Any]) -> Dict[str, Any]:
    target = rxn["target"][0]
    return {
        "chemsys": "-".join(sorted(target_elements(rxn))),
        "target": name_of(target),
        "target_mp_id": target.get("mp_id"),
        "precursors": [name_of(m) for m in rxn["precursors"]],
        "impure": bool(rxn["impurity_phase"]),
        "impurity_phases": [name_of(m) for m in rxn["impurity_phase"]],
        "temp_c": max_heating_temp_c(rxn),
        "doi": rxn["DOI"],
    }


def system_row(recipes: List[Dict[str, Any]]) -> Dict[str, Any]:
    n_impure = sum(r["impure"] for r in recipes)
    temps = [r["temp_c"] for r in recipes if r["temp_c"] is not None]
    low = [r for r in recipes if r["temp_c"] is not None and r["temp_c"] <= LOW_T_C]
    named = Counter(p for r in recipes for p in r["impurity_phases"])
    return {
        "pure_count": len(recipes) - n_impure,
        "impure_count": n_impure,
        "impurity_rate": round(n_impure / len(recipes), 4),
        "median_temp_c": round(statistics.median(temps), 1) if temps else None,
        "recipes_with_temp": len(temps),
        "pure_count_le_500c": sum(not r["impure"] for r in low),
        "impure_count_le_500c": sum(r["impure"] for r in low),
        "top_impurities": [p for p, _ in named.most_common(4)],
    }


def build(rxns: List[Dict[str, Any]], previous: Dict[str, Any]) -> tuple:
    parsed = [parse(r) for r in rxns]
    counted = [r for r in parsed if r["chemsys"]]
    systems: Dict[str, List[Dict[str, Any]]] = defaultdict(list)
    pairs: Dict[str, Counter] = defaultdict(Counter)
    for r in counted:
        systems[r["chemsys"]].append(r)
        for pair in itertools.combinations(sorted(PAIR_ELEMENTS & set(r["chemsys"].split("-"))), 2):
            pairs["-".join(pair)].update(r["impurity_phases"])
    rows = {k: system_row(systems[k]) for k in sorted(systems)}

    samples = [
        r for r in counted
        if r["impure"] and CHALCOGENS_HALOGENS & set(r["chemsys"].split("-")) and set(r["impurity_phases"]) != {"unknown"}
    ][:SAMPLE_SIZE]
    base = {
        "source_repo": "https://github.com/slee-lab/solid-state-recipes-with-impurity",
        "figshare_doi": "10.6084/m9.figshare.30423274",
        "citation": "Lee, Cruse, Baibakova, Ceder, Jain, Scientific Data 12:1969 (2025)",
        "license": "CC BY 4.0",
        "source_file_md5": SOURCE_MD5,
    }
    n_impure_all = sum(r["impure"] for r in parsed)
    n_impure = sum(r["impure"] for r in counted)
    old_prov = previous["dataset_provenance"]
    provenance = {
        # Totals of the dataset as published
        "lbnl_80k_impurity_dataset": {
            **base,
            "describes": "the dataset as published",
            "total_recipes": len(parsed),
            "total_reactions_parsed": len(parsed),
            "phase_pure_recipes": len(parsed) - n_impure_all,
            "phase_impure_failed_recipes": n_impure_all,
            "impure_failed_reactions_count": n_impure_all,
        },
        # Totals of the rows in this file, plus the published totals they were read from
        "lbnl_solid_state_impurity_dataset": {
            **base,
            "describes": "the rows of chemsys_impurity_priors (total_*_parsed and *_reactions_count: as published)",
            "total_recipes": len(counted),
            "phase_pure_recipes": len(counted) - n_impure,
            "phase_impure_failed_recipes": n_impure,
            "recipes_left_out_no_target_elements": len(parsed) - len(counted),
            "total_reactions_parsed": len(parsed),
            "impure_failed_reactions_count": n_impure_all,
            "built_by": "scripts/build_negative_synthesis_priors.py",
            "notes": (
                "pure means no impurity reported; recipes were text-mined by a language model; "
                "temperatures are the highest heating step reported in the paper, not per recipe"
            ),
        },
        **{k: v for k, v in old_prov.items() if k.startswith("alab_")},
    }
    priors = {
        "dataset_provenance": provenance,
        "chemsys_impurity_priors": rows,
        "element_pair_impurity_sinks": {k: [p for p, _ in pairs[k].most_common(5)] for k in sorted(pairs) if pairs[k]},
        "chalcogenide_halide_impure_recipes": [
            {
                "doi": r["doi"],
                "target_formula": r["target"],
                "target_mp_id": r["target_mp_id"],
                "chemsys": r["chemsys"],
                "precursors": r["precursors"],
                "impurity_phases": r["impurity_phases"],
                "max_heating_temp_c": r["temp_c"],
            }
            for r in samples
        ],
        "alab_precursor_genome_stalls_by_element": previous["alab_precursor_genome_stalls_by_element"],
        "alab_negative_reaction_samples": previous["alab_negative_reaction_samples"],
    }
    return priors, counted


def dump_compact(payload: Dict[str, Any]) -> str:
    """JSON with one line per second-level item: small, and still readable in a diff."""
    sections = []
    for name, section in payload.items():
        if isinstance(section, dict):
            body = ",\n".join(f"  {json.dumps(k, ensure_ascii=False)}: {json.dumps(v, ensure_ascii=False)}" for k, v in section.items())
            sections.append(f" {json.dumps(name)}: {{\n{body}\n }}")
        else:
            body = ",\n".join(f"  {json.dumps(v, ensure_ascii=False)}" for v in section)
            sections.append(f" {json.dumps(name)}: [\n{body}\n ]")
    return "{\n" + ",\n".join(sections) + "\n}\n"


def write_recipes(recipes: List[Dict[str, Any]]) -> None:
    text = io.StringIO()
    writer = csv.writer(text, lineterminator="\n")
    writer.writerow(["chemsys", "target", "precursors", "impure", "impurity_phases", "max_heating_temp_c_in_paper", "doi"])
    for r in sorted(recipes, key=lambda r: (r["chemsys"], r["doi"], r["target"])):
        writer.writerow([
            r["chemsys"], r["target"], " | ".join(r["precursors"]), int(r["impure"]),
            " | ".join(r["impurity_phases"]), "" if r["temp_c"] is None else r["temp_c"], r["doi"],
        ])
    RECIPES.write_bytes(gzip.compress(text.getvalue().encode("utf-8"), 9, mtime=0))


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("dataset", type=Path)
    args = ap.parse_args()
    raw = args.dataset.read_bytes()
    if hashlib.md5(raw).hexdigest() != SOURCE_MD5:
        raise SystemExit("Dataset does not match the published checksum")
    priors, counted = build(json.loads(gzip.decompress(raw)), json.loads(PRIORS.read_text(encoding="utf-8")))
    PRIORS.write_text(dump_compact(priors), encoding="utf-8", newline="\n")
    write_recipes(counted)
    print(json.dumps(priors["dataset_provenance"]["lbnl_solid_state_impurity_dataset"], indent=2))
    print(f"{len(priors['chemsys_impurity_priors'])} systems; {PRIORS.stat().st_size} and {RECIPES.stat().st_size} bytes")


if __name__ == "__main__":
    main()
