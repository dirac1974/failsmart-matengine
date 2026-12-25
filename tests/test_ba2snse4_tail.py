"""The table "What could absorb below the gap" in docs/BA2SNSE4.md follows from the stored runs."""
import re
import runpy
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def test_table_matches_the_stored_runs():
    tail = runpy.run_path(str(ROOT / "scripts" / "ba2snse4_tail.py"))
    got = tail["shifts"]("hse")
    text = (ROOT / "docs" / "BA2SNSE4.md").read_text(encoding="utf-8")
    table = text.split("## What could absorb below the gap")[1].split("**Second phases.**")[0]
    shown = {}
    for names, values in re.findall(r"^\| ((?:Sn|V|Se)_[^|]+) \| ([^|]+) \|", table, re.M):
        numbers = [float(x) for x in re.findall(r"-?\d+\.\d+", values)]
        names = names.split(", ")
        shown.update(zip(names, numbers if len(numbers) == len(names) else numbers * len(names)))
    assert shown == got
