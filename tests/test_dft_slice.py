"""Unit tests of the DFT run kit (task G5).

``tests/fixtures/qe/si_pbesol_bands.out`` is a real pw.x output (see the README beside it).
Tests that need other levels build them by editing that real output or by replacing the parser's
result; those numbers are invented test inputs, not calculations, and are named as such.
"""

import copy
import json
import os
import re
import shutil
import subprocess
from pathlib import Path

import pytest

from failsmart_matengine import dft_slice as dft
from failsmart_matengine import gap_model

REAL_PARSER = dft.parse_pw_output
ROOT = Path(__file__).resolve().parents[1]
FIXTURE = ROOT / "tests" / "fixtures" / "qe" / "si_pbesol_bands.out"


def _edited(tmp_path, *subs):
    text = FIXTURE.read_text(encoding="utf-8")
    for old, new in subs:
        assert old in text, old
        text = text.replace(old, new)
    p = tmp_path / "edited.out"
    p.write_text(text, encoding="utf-8")
    return p


def test_real_silicon_output_is_parsed():
    r = dft.parse_pw_output(FIXTURE)
    assert r["converged"] and r["calculation"] == "scf"
    assert not r["spin_orbit"] and not r["hybrid"] and dft._is_pbesol(r["functional"])
    assert r["composition"] == {"Si": 2} and r["n_electrons"] == 8
    assert r["n_bands"] > 4 and len(r["k_points"]) == r["n_kpoints"]
    assert r["min_direct_gap_ev"] > r["gap_ev"] > 0  # silicon is indirect
    assert r["pseudopotentials"][0]["md5"] == dft.pseudo_table()["sets"]["pbesol_sr"]["elements"]["Si"]["md5"]


def test_unconverged_or_truncated_output_is_not_converged(tmp_path):
    assert not dft.parse_pw_output(_edited(tmp_path, ("convergence has been achieved", "x")))["converged"]
    assert not dft.parse_pw_output(_edited(tmp_path, ("JOB DONE.", "")))["converged"]


def test_output_without_empty_bands_raises(tmp_path):
    text = FIXTURE.read_text(encoding="utf-8")
    line = re.search(r".*highest occupied, lowest unoccupied level.*", text)[0]
    with pytest.raises(dft.DFTParseError, match="no empty bands"):
        dft.parse_pw_output(_edited(tmp_path, (line, "     highest occupied level (ev):     6.0")))


def test_band_edges_that_disagree_with_the_bands_raise(tmp_path):
    text = FIXTURE.read_text(encoding="utf-8")
    line = re.search(r".*highest occupied, lowest unoccupied level.*", text)[0]
    with pytest.raises(dft.DFTParseError, match="disagree"):
        dft.parse_pw_output(_edited(tmp_path, (line, "     highest occupied, lowest unoccupied level (ev):     1.0000    9.0000")))


def _with_results(monkeypatch, path):
    monkeypatch.setattr(gap_model, "DFT_RESULTS_JSON", path)
    gap_model.clear_caches()


@pytest.fixture(autouse=True)
def _reset():
    yield
    gap_model.clear_caches()


def test_semilocal_gap_never_reaches_the_pipeline(tmp_path, monkeypatch):
    out = tmp_path / "r.json"
    r = dft.collect([FIXTURE], out, ["mp-149"])["results"]["mp-149"]
    assert r["gap_level"] == "SEMILOCAL_ONLY" and r["usable_as_candidate_gap"] is False
    assert r["sigma_ev"] is None
    _with_results(monkeypatch, out)
    assert gap_model.dft_gap_table() == {}
    assert gap_model.resolve_gap("mp-149", 0.6, {"Si": 1})["basis"] == "HEURISTIC"


def _fake(monkeypatch, gaps):
    """Replace the parser: file name -> invented gap, composition taken from the id's structure."""
    base = REAL_PARSER(FIXTURE)

    def fake(path):
        entry, kind = Path(path).stem.split("__")
        r = copy.deepcopy(base)
        comp = {}
        for s in dft.load_structure(entry)["sites"]:
            comp[s[0]] = comp.get(s[0], 0) + 1
        r.update(file=Path(path).name, composition=comp, gap_ev=gaps[(entry, kind)],
                 hybrid=kind == "hyb", spin_orbit=kind == "soc")
        return r

    monkeypatch.setattr(dft, "parse_pw_output", fake)


def _collect_fake(tmp_path, monkeypatch, gaps):
    _fake(monkeypatch, gaps)
    paths = []
    for e, k in gaps:
        p = tmp_path / f"{e}__{k}.out"
        p.write_text("", encoding="utf-8")
        paths.append(p)
    return dft.collect(paths, tmp_path / "r.json", [e for e, _ in gaps])


def test_candidate_with_semilocal_gap_only_has_no_best_gap(tmp_path, monkeypatch):
    r = _collect_fake(tmp_path, monkeypatch, {("mp-1218912", "soc"): 0.5, ("mp-1218912", "nosoc"): 0.7})
    e = r["results"]["mp-1218912"]
    assert e["best_gap_ev"] is None and e["components"]["pbesol_soc_ev"] == 0.5


def test_best_gap_rule_and_sigma_need_three_controls(tmp_path, monkeypatch):
    def entry(e, hyb):
        return {(e, "hyb"): hyb, (e, "nosoc"): 0.7, (e, "soc"): 0.5}

    gaps = {**entry("mp-1218912", 1.5), **entry("mp-149", 1.3), **entry("mp-406", 1.6), **entry("mp-10695", 3.5)}
    r = _collect_fake(tmp_path, monkeypatch, gaps)
    assert r["results"]["mp-1218912"]["best_gap_ev"] == pytest.approx(1.3)
    # Silicon is a control but not a benchmark row: two controls are counted, so no error bar is set.
    assert r["sigma"]["n_controls"] == 2 and r["sigma"]["sigma_ev"] is None
    _with_results(monkeypatch, tmp_path / "r.json")
    got = gap_model.resolve_gap("mp-1218912", 0.5, {"Sn": 1, "S": 1, "Se": 1})
    assert (got["basis"], got["gap_ev"]) == ("COMPUTED_HERE", 1.3)

    gaps.update(entry("mp-5342", 2.65))
    r = _collect_fake(tmp_path, monkeypatch, gaps)
    errs = [1.4 - 1.5, 3.3 - 3.72, 2.45 - 2.65]
    assert r["sigma"]["sigma_ev"] == pytest.approx((sum(x * x for x in errs) / 3) ** 0.5, abs=1e-4)
    assert r["results"]["mp-1218912"]["sigma_ev"] == r["sigma"]["sigma_ev"]


def test_rule_is_refused_when_a_component_is_metallic(tmp_path, monkeypatch):
    r = _collect_fake(tmp_path, monkeypatch, {
        ("mp-1218912", "hyb"): 0.6, ("mp-1218912", "nosoc"): 0.1, ("mp-1218912", "soc"): -0.05})
    e = r["results"]["mp-1218912"]
    assert e["best_gap_ev"] is None and any("additive rule" in p for p in e["problems"])


def test_wrong_material_is_refused(tmp_path):
    with pytest.raises(ValueError, match="is not mp-406"):
        dft.collect([FIXTURE], tmp_path / "r.json", ["mp-406"])


def test_run_folders(tmp_path):
    plan = dft.prepare(["mp-22982"], tmp_path, "pbesol_soc")
    folder = plan["folders"][0]
    scf = (folder / "pbesol_soc.scf.in").read_text(encoding="utf-8")
    assert "lspinorb = .true." in scf and "input_dft" not in scf
    # CuBiS2, 4 formula units: 4 * (19 + 15 + 2 * 6) = 184 electrons, one per spinor band
    assert int(re.search(r"nbnd = (\d+)", scf)[1]) > 184
    assert "--start" in (folder / "run.sh").read_text(encoding="utf-8")
    hyb = dft.prepare(["mp-149"], tmp_path, "hse_nosoc")["folders"][0]
    a = (hyb / "pbesol_nosoc.scf.in").read_text(encoding="utf-8")
    b = (hyb / "hse_nosoc.scf.in").read_text(encoding="utf-8")
    assert a.split("K_POINTS")[1] == b.split("K_POINTS")[1]
    k = [int(x) for x in b.split("K_POINTS automatic")[1].split()[:3]]
    q = [int(x) for x in re.findall(r"nqx\d = (\d+)", b)]
    assert all(n % d == 0 for n, d in zip(k, q))
    with pytest.raises(ValueError):
        dft.pw_input(dft.load_structure("mp-149"), "hse_nosoc", "nscf", (6, 6, 6))


def test_queue_is_smallest_first():
    n = [x[0] for x in dft.queue()]
    assert n and n == sorted(n)


def test_committed_control_results_are_labelled():
    """If results are committed, unusable entries say so and carry hashes of what was run."""
    p = ROOT / "data" / "dft_results.json"
    if not p.exists():
        pytest.skip("no results committed")
    for e in json.loads(p.read_text(encoding="utf-8"))["results"].values():
        assert e["usable_as_candidate_gap"] is (e["gap_level"] == "HYBRID_PLUS_SOC_SHIFT")
        assert all(r["output_sha256"] and r["input_sha256"] for r in e["runs"])


def test_meshes_respect_the_lattice_symmetry():
    """AgGaS2 (body-centred): the first runs with a reduced cell and unequal grids stopped in pw.x."""
    s = dft.standard_primitive(dft.load_structure("mp-5342"))
    lengths = [sum(x * x for x in v) ** 0.5 for v in s["lattice"]]
    assert max(lengths) - min(lengths) < 1e-6
    assert dft.symmetric_mesh(s, (3, 3, 4)) == (4, 4, 4)
    assert dft.symmetric_mesh(dft.standard_primitive(dft.load_structure("mp-23072")), (4, 4, 2)) == (4, 4, 2)


def test_unsound_tellurium_file_is_refused(tmp_path):
    with pytest.raises(ValueError, match="not usable"):
        dft.prepare(["mp-406"], tmp_path, "pbesol_soc")


def test_soc_run_with_another_ground_state_is_ignored(tmp_path, monkeypatch):
    gaps = {("mp-1218912", "hyb"): 1.5, ("mp-1218912", "nosoc"): 0.7, ("mp-1218912", "soc"): 0.5}
    _fake(monkeypatch, gaps)
    fake = dft.parse_pw_output

    def shifted(path):
        r = fake(path)
        if r["spin_orbit"]:
            r["total_energy_ev"] -= 100.0
        return r

    monkeypatch.setattr(dft, "parse_pw_output", shifted)
    paths = [tmp_path / f"{e}__{k}.out" for e, k in gaps]
    for p in paths:
        p.write_text("", encoding="utf-8")
    e = dft.collect(paths, tmp_path / "r.json", [e for e, _ in gaps])["results"]["mp-1218912"]
    assert e["best_gap_ev"] is None and any("may be unsound" in p for p in e["problems"])


def test_committed_control_results_follow_from_the_committed_outputs(tmp_path):
    """data/dft_results.json is what ``collect`` gives for the pw.x outputs in data/dft_control_runs.zip."""
    import zipfile

    with zipfile.ZipFile(ROOT / "data" / "dft_control_runs.zip") as z:
        z.extractall(tmp_path)
    committed = json.loads((ROOT / "data" / "dft_results.json").read_text(encoding="utf-8"))
    pairs = [(f, i) for i in committed["results"] for f in sorted((tmp_path / i).iterdir())]
    again = dft.collect([f for f, _ in pairs], tmp_path / "again.json", [i for _, i in pairs])
    assert json.loads(json.dumps(again)) == committed


@pytest.fixture()
def silicon_runs(tmp_path):
    """The four real silicon runs, unpacked so that a test can damage one of them."""
    import zipfile

    with zipfile.ZipFile(ROOT / "data" / "dft_control_runs.zip") as z:
        z.extractall(tmp_path, [n for n in z.namelist() if n.startswith("mp-149/")])
    return {p.name: p for p in (tmp_path / "mp-149").rglob("*.out")}


def _collect_silicon(runs, tmp_path):
    files = sorted(runs.values())
    return dft.collect(files, tmp_path / "r.json", ["mp-149"] * len(files))["results"]["mp-149"]


def test_undamaged_silicon_runs_give_a_gap(silicon_runs, tmp_path):
    assert _collect_silicon(silicon_runs, tmp_path)["usable_as_candidate_gap"] is True


@pytest.mark.parametrize("name,old,new", [
    ("hse_nosoc.scf.out", "EXX self-consistency reached", "x"),
    ("hse_nosoc.scf.out", "02fab3f35e82123ef5bf1cb05d5b1a5e", "0" * 32),
])
def test_damaged_hybrid_run_gives_no_gap(silicon_runs, tmp_path, name, old, new):
    """Unconverged exchange, or a pseudopotential that is not on file."""
    p = silicon_runs[name]
    text = p.read_text(encoding="utf-8")
    assert old in text
    p.write_text(text.replace(old, new), encoding="utf-8")
    assert _collect_silicon(silicon_runs, tmp_path)["usable_as_candidate_gap"] is False


def test_reference_run_on_another_mesh_gives_no_gap(silicon_runs, tmp_path):
    p = silicon_runs["pbesol_nosoc.scf.out"]
    assert dft.parse_pw_output(p)["k_points"] != dft.parse_pw_output(FIXTURE)["k_points"]
    p.write_bytes(FIXTURE.read_bytes())
    assert _collect_silicon(silicon_runs, tmp_path)["usable_as_candidate_gap"] is False


def test_band_run_without_its_self_consistent_run_is_refused(silicon_runs, tmp_path):
    del silicon_runs["pbesol_soc.scf.out"]
    assert _collect_silicon(silicon_runs, tmp_path)["usable_as_candidate_gap"] is False


def test_ba2snse4_masses_follow_from_the_committed_runs():
    """The numbers in docs/BA2SNSE4.md come from data/ba2snse4_band_runs.zip."""
    import importlib.util

    spec = importlib.util.spec_from_file_location("carrier_masses", ROOT / "scripts" / "carrier_masses.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    r = mod.main()
    assert r["valence_maximum_at_gamma"] and r["conduction_minimum_at_gamma"]
    assert r["gap_pbesol_no_soc_ev"] == pytest.approx(1.30, abs=0.005)
    assert [r[f"step_{s}_per_angstrom"][c]["conductivity"] for c in ("electron", "hole") for s in ("0.04", "0.08")] == \
        pytest.approx([0.26, 0.28, 0.63, 0.82], abs=0.006)


FAKE_PW = r"""#!/usr/bin/env bash
# Stands in for mpirun + pw.x: "clash" stops as pw.x does unless symmetry is off, "other" always fails.
while [ "$1" != "-in" ]; do shift; done
echo run >> calls.txt
if [ "$FAKE" = other ]; then echo "Error in routine electrons (1):"; exit 1; fi
if [ "$FAKE" = clash ] && ! grep -q "nosym = .true." "$2"; then echo "Error in routine scale_sym_ops (6):"; exit 1; fi
echo "JOB DONE."
"""


@pytest.mark.parametrize("kind,calls,code", [("none", 1, 0), ("clash", 2, 0), ("other", 1, 1)])
def test_run_script_repeats_only_the_symmetry_error_without_symmetry(tmp_path, kind, calls, code):
    """The pw.x here is a stand-in; the real error and repair are described in docs/DFT_RUN_KIT.md."""
    bash = shutil.which("bash")
    if not bash or "system32" in bash.lower():
        pytest.skip("needs a POSIX bash")
    deck = dft.pw_input(dft.load_structure("mp-149"), "hse_nosoc", "scf", (4, 4, 4), (2, 2, 2))
    (tmp_path / "s.in").write_bytes(deck.encode())
    (tmp_path / "run.sh").write_bytes(dft._RUN_SH.format(steps="s:pbe_sr").encode())
    (tmp_path / "fake.sh").write_bytes(FAKE_PW.encode())
    env = {**os.environ, "PSEUDO_ROOT": ".", "MPIRUN": "bash fake.sh", "FAKE": kind}
    done = subprocess.run([bash, "run.sh", "--start"], cwd=tmp_path, env=env, capture_output=True, text=True, timeout=60)
    assert done.returncode == code, done.stderr
    assert len((tmp_path / "calls.txt").read_text().split()) == calls
    text = (tmp_path / "s.in").read_text()
    assert text.count("nosym = .true.") == (kind == "clash") and text.replace("  nosym = .true.\n", "") == deck
    assert (tmp_path / "s.symmetry_error.txt").exists() == (kind == "clash")
