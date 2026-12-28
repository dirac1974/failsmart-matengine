"""DFT run kit: write pw.x run folders, parse their outputs, collect gaps for the pipeline.

Nothing in this module starts a long calculation by itself. ``prepare`` writes inputs,
a person (or a CI job) runs them, ``collect`` reads the outputs back.

Levels
------
``pbesol_soc``    PBEsol with spin-orbit coupling (noncollinear, fully relativistic potentials).
``pbesol_nosoc``  PBEsol without spin-orbit (scalar-relativistic potentials).
``hse_nosoc``     screened hybrid (pw.x ``input_dft = 'hse'``) without spin-orbit, PBE
                  scalar-relativistic potentials, plus the PBEsol run on the same k-mesh
                  that the best-gap rule needs.

Best-gap rule
-------------
``best = E_hybrid(no SOC) - (E_PBEsol(no SOC) - E_PBEsol(SOC))``. The first two terms must
come from the same k-points, so that their difference is a functional shift and not a mesh
difference. The SOC term may come from a denser mesh, which then also supplies the k-points
of the band edges.

What reaches the pipeline
-------------------------
Every entry written by ``collect`` carries ``gap_level`` and ``usable_as_candidate_gap``.
Only ``HYBRID_PLUS_SOC_SHIFT`` entries are usable; ``gap_model.dft_gap_table`` drops all
others. A semilocal gap is stored in ``components`` with ``best_gap_ev = None``, except for a
control compound (a compound with a measured gap), where ``best_gap_ev`` holds the best value
available and the label says ``SEMILOCAL_ONLY``. Such an entry is still not usable.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import re
import shutil
import subprocess
import sys
import tarfile
import time
import urllib.request
from collections import Counter
from functools import lru_cache
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np

_REPO_ROOT = Path(__file__).resolve().parents[1]
CACHE_JSON = _REPO_ROOT / "data" / "mp_live_candidates_cache.json"
CONTROLS_JSON = _REPO_ROOT / "data" / "dft_control_structures.json"
PSEUDO_JSON = _REPO_ROOT / "data" / "dft_pseudopotentials.json"
SUMMARY_JSON = _REPO_ROOT / "outputs" / "live_mp_discovery_summary.json"
DEFAULT_OUT = _REPO_ROOT / "data" / "dft_results.json"
BENCHMARK_JSON = _REPO_ROOT / "runs" / "benchmark.json"

LEVELS = ("pbesol_soc", "pbesol_nosoc", "hse_nosoc")
USABLE_LEVEL = "HYBRID_PLUS_SOC_SHIFT"
SEMILOCAL_LEVEL = "SEMILOCAL_ONLY"
MIN_CONTROLS_FOR_SIGMA = 3
_RY_EV = 13.605693
# Guard against a broken fully relativistic file, which showed up as 6 Ry per atom in CdTe (the Te file).
# Sound pairs run for this kit stayed below 0.1 Ry per atom. Cd compounds trip the guard too, because the two
# Cd files differ in model core charge; that is a refusal to check by hand, not proof of a fault.
MAX_SOC_ENERGY_SHIFT_RY = 0.5

# Numerical settings (ASSUMED defaults; converge them for each material before relying on 0.05 eV).
SCF_SPACING = 0.25      # 1/angstrom, including 2 pi
DENSE_SPACING = 0.15
# Hybrid runs use one mesh for k and for the exchange sum. A coarse exchange mesh is the largest
# numerical error of the whole kit: see the silicon scan in docs/DFT_RUN_KIT.md.
HYBRID_SPACING = 0.52
ECUT_MARGIN = 1.0       # multiplies the PseudoDojo "normal" cutoff hint


class DFTParseError(ValueError):
    """The output cannot give a trustworthy gap."""


# ----------------------------------------------------------------------------
# Structures and pseudopotentials
# ----------------------------------------------------------------------------

@lru_cache(maxsize=1)
def pseudo_table() -> Dict[str, Any]:
    return json.loads(PSEUDO_JSON.read_text(encoding="utf-8"))


@lru_cache(maxsize=1)
def _cache_entries() -> Dict[str, Dict[str, Any]]:
    return {r["mp_id"]: r for r in json.loads(CACHE_JSON.read_text(encoding="utf-8"))}


def load_structure(entry_id: str) -> Dict[str, Any]:
    """Lattice (angstrom) and fractional sites for a cached entry or a control compound."""
    # Controls first: a control (BiOI) can also be a candidate, and new control runs use the experimental structure.
    found = _control_structure(entry_id) or _cached_structure(entry_id)
    if found is None:
        raise KeyError(f"{entry_id}: no structure in {CACHE_JSON.name} or {CONTROLS_JSON.name}")
    return found


def _control_structure(entry_id: str) -> Optional[Dict[str, Any]]:
    ctrl = json.loads(CONTROLS_JSON.read_text(encoding="utf-8"))["structures"].get(entry_id)
    if ctrl is None:
        return None
    return {
        "id": entry_id, "formula": ctrl["formula"], "lattice": ctrl["lattice"], "sites": ctrl["sites"],
        "source": f"Crystallography Open Database {ctrl['cod_id']} (LITERATURE, experimental geometry)",
    }


def _cached_structure(entry_id: str) -> Optional[Dict[str, Any]]:
    rec = _cache_entries().get(entry_id)
    if rec is not None:
        sd = rec["structure_dict"]
        sites = []
        for site in sd["sites"]:
            sp = site["species"]
            if len(sp) != 1 or abs(float(sp[0].get("occu", 1)) - 1.0) > 1e-9:
                raise ValueError(f"{entry_id}: disordered site, not supported")
            el = re.sub(r"[^A-Za-z]", "", str(sp[0]["element"]))
            sites.append([el, *[float(x) for x in site["abc"]]])
        return {
            "id": entry_id, "formula": rec["formula_pretty"], "lattice": sd["lattice"]["matrix"], "sites": sites,
            "source": "Materials Project structure from data/mp_live_candidates_cache.json (MP_DFT relaxed geometry)",
        }
    return None


def _input_structure(path: Path) -> Dict[str, Any]:
    """Lattice and sites written in a pw.x input of this kit."""
    text = path.read_text(encoding="utf-8")
    m = re.search(r"CELL_PARAMETERS angstrom\n(.*?)ATOMIC_POSITIONS crystal\n(.*?)K_POINTS", text, re.S)
    if not m:
        raise ValueError(f"{path}: no cell found")
    sites = [ln.split() for ln in m[2].strip().splitlines()]
    return {"lattice": [[float(x) for x in ln.split()] for ln in m[1].strip().splitlines()],
            "sites": [[s[0], *map(float, s[1:4])] for s in sites]}


def _same_crystal(a: Dict[str, Any], b: Dict[str, Any]) -> bool:
    """Same atoms in the same places: volume per atom within 0.1 % and positions within 0.001 of the mean atomic spacing."""
    from pymatgen.analysis.structure_matcher import StructureMatcher
    from pymatgen.core import Structure

    x, y = (Structure(s["lattice"], [t[0] for t in s["sites"]], [t[1:] for t in s["sites"]]) for s in (a, b))
    if abs((x.volume / len(x)) / (y.volume / len(y)) - 1.0) > 1e-3:
        return False
    rms = StructureMatcher(scale=False).get_rms_dist(x, y)
    return rms is not None and rms[0] < 1e-3


def structure_that_was_run(entry_id: str, files: Sequence[Path], stored: Optional[Dict[str, Any]] = None) -> Tuple[str, Optional[bool]]:
    """(source, is it the experimental geometry) of a run, read from its archived inputs.

    What is stored for the id today is not proof of what was run: two controls were run in the database's relaxed
    cell and labelled experimental. Without an archived input the stored label is given and the answer is None.
    ``stored`` names the one structure to compare with, instead of those on file for the id.
    """
    inputs = [f.with_suffix(".in") for f in files if f.with_suffix(".in").exists()]
    if not inputs:
        return (stored or load_structure(entry_id))["source"] + "; not checked, no input archived", None
    known = [stored] if stored else [s for s in (_control_structure(entry_id), _cached_structure(entry_id)) if s]
    sources = {next((s["source"] for s in known if _same_crystal(_input_structure(p), s)), None) for p in inputs}
    if len(sources) != 1 or None in sources:
        return "unknown: the archived inputs match no single stored structure", False
    source = sources.pop()
    return source, "experimental geometry" in source


def standard_primitive(struct: Dict[str, Any], symprec: float = 0.01) -> Dict[str, Any]:
    """Same crystal in spglib's standard primitive cell.

    Reduced cells of centred lattices have vectors of unequal length that symmetry relates. pw.x then
    picks real-space grids that break the symmetry, and hybrid runs stop ("rotation not compatible with FFT grid").
    """
    import spglib

    species = sorted({s[0] for s in struct["sites"]})
    cell = (struct["lattice"], [s[1:] for s in struct["sites"]], [species.index(s[0]) for s in struct["sites"]])
    std = spglib.standardize_cell(cell, to_primitive=True, no_idealize=False, symprec=symprec)
    if std is None:
        raise ValueError(f"{struct['id']}: spglib could not standardise the cell")
    lat, pos, num = std
    ratio = len(cell[2]) // len(num)
    if Counter({k: v * ratio for k, v in Counter(num.tolist()).items()}) != Counter(cell[2]):
        raise ValueError(f"{struct['id']}: the standard cell has another composition")
    return {**struct, "lattice": [[float(x) for x in v] for v in lat],
            "sites": [[species[n], *[float(x) % 1.0 for x in p]] for p, n in zip(pos, num)]}


def _reciprocal_lengths(lattice: Sequence[Sequence[float]]) -> np.ndarray:
    return np.linalg.norm(2.0 * math.pi * np.linalg.inv(np.array(lattice, dtype=float)).T, axis=1)


def k_mesh(lattice: Sequence[Sequence[float]], spacing: float, even: bool = True) -> Tuple[int, int, int]:
    out = []
    for b in _reciprocal_lengths(lattice):
        n = max(1, math.ceil(b / spacing - 1e-6))
        out.append(n + n % 2 if even else n)
    return tuple(out)  # type: ignore[return-value]


def symmetric_mesh(struct: Dict[str, Any], mesh: Sequence[int]) -> Tuple[int, int, int]:
    """The mesh itself if the crystal's symmetry maps it onto itself, else the cube of its largest division."""
    import spglib

    species = sorted({s[0] for s in struct["sites"]})
    sym = spglib.get_symmetry((struct["lattice"], [s[1:] for s in struct["sites"]],
                               [species.index(s[0]) for s in struct["sites"]]), symprec=0.01)
    n = np.array(mesh)
    for w in sym["rotations"]:
        m = np.rint(np.linalg.inv(w).T).astype(int)  # action on reciprocal coordinates
        if np.any((m * n[:, None]) % n[None, :]):
            return (int(n.max()),) * 3
    return tuple(int(x) for x in n)  # type: ignore[return-value]


def q_mesh(lattice: Sequence[Sequence[float]], k: Sequence[int], spacing: float = HYBRID_SPACING) -> Tuple[int, int, int]:
    """Smallest exchange mesh that divides the k-mesh and is at least as fine as ``spacing``."""
    out = []
    for b, n in zip(_reciprocal_lengths(lattice), k):
        divisors = [d for d in range(1, n + 1) if n % d == 0]
        out.append(next((d for d in divisors if b / d <= spacing), n))
    return tuple(out)  # type: ignore[return-value]


def _electrons(sites: Sequence[Sequence[Any]], pset: str) -> int:
    el = pseudo_table()["sets"][pset]["elements"]
    n = sum(el[s[0]]["z_valence"] for s in sites)
    if abs(n - round(n)) > 1e-6:
        raise ValueError("non-integer electron count")
    n = int(round(n))
    if n % 2:
        raise ValueError("odd number of electrons per cell: a fixed-occupation gap is not defined")
    return n


# ----------------------------------------------------------------------------
# Input decks
# ----------------------------------------------------------------------------

def _pseudo_set(level: str) -> str:
    return {"pbesol_soc": "pbesol_fr", "pbesol_nosoc": "pbesol_sr", "hse_nosoc": "pbe_sr"}[level]


def pw_input(
    struct: Dict[str, Any], level: str, calculation: str, k: Sequence[int],
    nq: Optional[Sequence[int]] = None, ecutwfc: Optional[float] = None,
) -> str:
    """One pw.x input. ``pseudo_dir`` is left out: run.sh sets ESPRESSO_PSEUDO for each level."""
    pset = _pseudo_set(level)
    table = pseudo_table()["sets"][pset]["elements"]
    species = sorted({s[0] for s in struct["sites"]})
    missing = [e for e in species if e not in table]
    if missing:
        raise ValueError(f"no {pset} pseudopotential for {missing}")
    for e in species:
        if "unsound" in table[e]:
            raise ValueError(f"{pset}/{e}.upf is not usable. {table[e]['unsound']}")
    if level == "hse_nosoc" and calculation != "scf":
        raise ValueError("pw.x cannot run a non-self-consistent hybrid calculation")
    nel = _electrons(struct["sites"], pset)
    soc = level == "pbesol_soc"
    nocc = nel if soc else nel // 2
    nbnd = nocc + max(8 if soc else 4, math.ceil(0.15 * nocc))
    if soc and nbnd % 2:
        nbnd += 1
    ecut = ecutwfc or 2.0 * ECUT_MARGIN * max(table[e]["ecut_ha"] for e in species)
    lines = [
        "&CONTROL",
        f"  calculation = '{calculation}'",
        f"  prefix = '{level}'",
        f"  outdir = './tmp_{level}'",
        "  verbosity = 'high'",
        "/",
        "&SYSTEM",
        "  ibrav = 0",
        f"  nat = {len(struct['sites'])}",
        f"  ntyp = {len(species)}",
        f"  ecutwfc = {ecut:.1f}",
        f"  nbnd = {nbnd}",
        "  occupations = 'fixed'",
    ]
    if soc:
        lines += ["  noncolin = .true.", "  lspinorb = .true."]
    if level == "hse_nosoc":
        q = nq or q_mesh(struct["lattice"], k)
        if any(n % d for n, d in zip(k, q)):
            raise ValueError("the exchange mesh must divide the k-mesh")
        lines += ["  input_dft = 'hse'", f"  ecutfock = {ecut:.1f}", f"  nqx1 = {q[0]}, nqx2 = {q[1]}, nqx3 = {q[2]}"]
    lines += ["/", "&ELECTRONS", "  conv_thr = 1.0d-8", "  mixing_beta = 0.4", "  electron_maxstep = 200", "/", "ATOMIC_SPECIES"]
    masses = pseudo_table()["masses_amu"]
    lines += [f"  {e}  {masses[e]:.4f}  {e}.upf" for e in species]
    lines.append("CELL_PARAMETERS angstrom")
    lines += ["  " + "  ".join(f"{x:.10f}" for x in v) for v in struct["lattice"]]
    lines.append("ATOMIC_POSITIONS crystal")
    lines += [f"  {s[0]}  " + "  ".join(f"{x:.10f}" for x in s[1:]) for s in struct["sites"]]
    lines += ["K_POINTS automatic", "  " + " ".join(str(n) for n in k) + " 0 0 0"]
    return "\n".join(lines) + "\n"


_RUN_SH = """#!/usr/bin/env bash
# Written by failsmart_matengine.dft_slice. Prints the plan; starts nothing without --start.
#   PSEUDO_ROOT  folder made by `python -m failsmart_matengine.dft_slice pseudos` (required)
#   NP, NK       MPI ranks and k-point pools (default 4 and 4)
#   PW           pw.x executable (default pw.x)
set -euo pipefail
cd "$(dirname "$0")"
STEPS=({steps})
if [ "${{1:-}}" != "--start" ]; then
  echo "Dry run. Steps: ${{STEPS[*]}}"
  echo "To run: PSEUDO_ROOT=/path/to/pseudos NP=4 NK=4 ./run.sh --start"
  exit 0
fi
: "${{PSEUDO_ROOT:?set PSEUDO_ROOT}}"
PSEUDO_ROOT="$(cd "$PSEUDO_ROOT" && pwd)"
export OMP_NUM_THREADS="${{OMP_NUM_THREADS:-1}}"
for s in "${{STEPS[@]}}"; do
  name="${{s%%:*}}"; export ESPRESSO_PSEUDO="$PSEUDO_ROOT/${{s##*:}}"
  echo "== $name"
  run() {{ ${{MPIRUN:-mpirun}} -np "${{NP:-4}}" "${{PW:-pw.x}}" -nk "${{NK:-4}}" -in "$name.in" > "$name.out"; }}
  if ! run; then
    # In some cells the grid that pw.x picks for the exchange step clashes with the crystal's symmetry. The same step
    # without symmetry has more k-points and takes several times as long (docs/DFT_RUN_KIT.md).
    grep -q "scale_sym_ops" "$name.out" && ! grep -q "nosym" "$name.in" || exit 1
    echo "== $name again, without symmetry"
    mv "$name.out" "$name.symmetry_error.txt"
    sed -i '/^&SYSTEM/a \\  nosym = .true.' "$name.in"
    run
  fi
done
"""


def _write(path: Path, text: str) -> Path:
    path.write_text(text, encoding="utf-8", newline="\n")
    return path


def _cost_note(n_atoms: int) -> str:
    if BENCHMARK_JSON.exists():
        return f"See the measured timings in runs/{BENCHMARK_JSON.name}; this cell has {n_atoms} atoms."
    return ("Not known: no benchmark has been run on this machine. "
            "Run `python -m failsmart_matengine.dft_slice benchmark` first.")


def prepare(
    ids: Sequence[str], out_dir: str | Path, level: str, *,
    k: Optional[Sequence[int]] = None, k_dense: Optional[Sequence[int]] = None, nq: Optional[Sequence[int]] = None,
    ecutwfc: Optional[float] = None,
) -> Dict[str, Any]:
    """Write one run folder per id. Starts nothing."""
    if level not in LEVELS:
        raise ValueError(f"level must be one of {LEVELS}")
    files: List[Path] = []
    folders: List[Path] = []
    for entry_id in ids:
        s = standard_primitive(load_structure(entry_id))
        folder = Path(out_dir) / f"{entry_id}_{level}"
        folder.mkdir(parents=True, exist_ok=True)
        folders.append(folder)
        steps: List[Tuple[str, str]] = []

        def add(lv: str, calc: str, mesh: Sequence[int], q: Optional[Sequence[int]] = None) -> None:
            name = f"{lv}.{calc}"
            files.append(_write(folder / f"{name}.in", pw_input(s, lv, calc, mesh, q, ecutwfc)))
            steps.append((name, _pseudo_set(lv)))

        if level == "hse_nosoc":
            mesh = tuple(k or symmetric_mesh(s, k_mesh(s["lattice"], HYBRID_SPACING, even=False)))
            q = tuple(nq or symmetric_mesh(s, q_mesh(s["lattice"], mesh)))
            add("pbesol_nosoc", "scf", mesh)
            add("hse_nosoc", "scf", mesh, q)
            mesh_note = f"k-mesh {mesh}, exchange mesh {q}"
        else:
            mesh = tuple(k or symmetric_mesh(s, k_mesh(s["lattice"], SCF_SPACING)))
            dense = tuple(k_dense or symmetric_mesh(s, k_mesh(s["lattice"], DENSE_SPACING)))
            add(level, "scf", mesh)
            add(level, "nscf", dense)
            mesh_note = f"k-mesh {mesh} self-consistent, {dense} for the gap"
        files.append(_write(folder / "run.sh", _RUN_SH.format(steps=" ".join(f"{a}:{b}" for a, b in steps))))
        files.append(_write(folder / "structure.json", json.dumps(s, indent=1) + "\n"))
        ecuts = sorted({re.search(r"ecutwfc = ([\d.]+)", (folder / f"{a}.in").read_text(encoding="utf-8"))[1] for a, _ in steps})
        files.append(_write(folder / "README.txt", "\n".join([
            f"{entry_id} {s['formula']} ({len(s['sites'])} atoms), level {level}",
            f"Structure: {s['source']}. Not relaxed here.",
            f"Meshes: {mesh_note}. Wavefunction cutoff: {', '.join(ecuts)} Ry.",
            "Pseudopotentials: PseudoDojo v0.4 standard, sets " + ", ".join(sorted({b for _, b in steps})) + ".",
            "Meshes and cutoffs are defaults, not converged for this material.",
            "Expected cost: " + _cost_note(len(s["sites"])),
            "run.sh prints the plan and starts nothing unless called with --start.",
            "A PBEsol gap alone is not a prediction of the real gap.", ""])))
    return {"files": files, "folders": folders, "level": level}


# ----------------------------------------------------------------------------
# Output parser
# ----------------------------------------------------------------------------

_K_HEAD = re.compile(r"^\s+k =\s*(-?\d+\.\d{4})\s*(-?\d+\.\d{4})\s*(-?\d+\.\d{4}).*bands \(ev\):", re.M)
_NUM = re.compile(r"-?\d+\.\d{4}")


def _final_bands(text: str) -> Tuple[List[Tuple[float, ...]], Optional[np.ndarray]]:
    """k-points and eigenvalues of the last printed set of bands."""
    start = max(text.rfind("End of self-consistent calculation"), text.rfind("End of band structure calculation"))
    if start < 0:
        return [], None
    block = text[start:]
    heads = list(_K_HEAD.finditer(block))
    ks, rows = [], []
    for i, h in enumerate(heads):
        body = block[h.end(): heads[i + 1].start() if i + 1 < len(heads) else len(block)]
        vals: List[float] = []
        for line in body.splitlines()[1:]:
            if not line.strip():
                if vals:
                    break
                continue
            if re.search(r"[A-Za-z]", line):
                break
            vals += [float(x) for x in _NUM.findall(line)]
        ks.append(tuple(float(x) for x in h.groups()))
        rows.append(vals)
    if not rows or len({len(r) for r in rows}) != 1:
        return ks, None
    return ks, np.array(rows)


def parse_pw_output(path: str | Path) -> Dict[str, Any]:
    """Read a pw.x output. Raises DFTParseError if it has no empty bands or does not state a gap."""
    p = Path(path)
    raw = p.read_bytes()
    text = raw.decode("utf-8", errors="replace").replace("\r\n", "\n")
    ver = re.search(r"Program PWSCF v\.(\S+) starts", text)
    if not ver:
        raise DFTParseError(f"{p.name}: not a pw.x output")
    nscf = "End of band structure calculation" in text
    done = "JOB DONE." in text
    if nscf:
        converged = done and "eigenvalues not converged" not in text
    else:
        converged = done and "convergence has been achieved" in text and "convergence NOT achieved" not in text
    hybrid = "EXX-fraction" in text or "EXX fraction" in text or "Fock energy" in text
    if hybrid and not nscf:
        converged = converged and "EXX self-consistency reached" in text

    edges = re.findall(r"highest occupied, lowest unoccupied level \(ev\):\s*(-?\d+\.\d+)\s*(-?\d+\.\d+)", text)
    if not edges:
        if "highest occupied level (ev)" in text:
            raise DFTParseError(f"{p.name}: no empty bands were calculated (raise nbnd)")
        if "the Fermi energy is" in text:
            raise DFTParseError(f"{p.name}: smeared occupations, no gap is stated")
        raise DFTParseError(f"{p.name}: no band edges found")
    vbm, cbm = (float(x) for x in edges[-1])

    def grab(rx: str, cast: Any = float) -> Any:
        m = re.search(rx, text)
        return cast(m[1]) if m else None

    nel = grab(r"number of electrons\s*=\s*([\d.]+)")
    nbnd = grab(r"number of Kohn-Sham states=\s*(\d+)", int)
    soc = bool(re.search(r"calculation with spin-orbit", text))
    nocc = int(round(nel)) if soc else int(round(nel / 2))
    if nbnd <= nocc:
        raise DFTParseError(f"{p.name}: {nbnd} bands for {nocc} occupied, no empty bands")
    ks, bands = _final_bands(text)
    direct = None
    if bands is not None and bands.shape[1] == nbnd:
        v, c = bands[:, nocc - 1], bands[:, nocc]
        if abs(v.max() - vbm) > 2e-3 or abs(c.min() - cbm) > 2e-3:
            raise DFTParseError(f"{p.name}: printed bands disagree with the stated band edges")
        direct = round(float((c - v).min()), 4)
    energies = re.findall(r"^!+\s+total energy\s+=\s+(-?\d+\.\d+) Ry", text, re.M)
    pseudos = [{"element": a, "file": Path(b.strip()).name, "md5": c} for a, b, c in re.findall(
        r"PseudoPot\. #\s*\d+ for\s+(\w+)\s+read from file:\s*\n\s*(\S+)\s*\n\s*MD5 check sum:\s*(\w+)", text)]
    atoms = re.findall(r"^\s+\d+\s+([A-Z][a-z]?)\d*\s+tau\(\s*\d+\) =", text, re.M)
    if atoms:
        nat = grab(r"number of atoms/cell\s*=\s*(\d+)", int)
        atoms = atoms[:nat]
    xc = grab(r"Exchange-correlation\s*=\s*(.+)", lambda s: s.strip())
    wall = re.findall(r"PWSCF\s+:.*?CPU\s+(.*?)\s*WALL", text)
    return {
        "file": p.name,
        "calculation": "nscf" if nscf else "scf",
        "converged": bool(converged),
        "vbm_ev": vbm, "cbm_ev": cbm, "gap_ev": round(cbm - vbm, 4), "min_direct_gap_ev": direct,
        "total_energy_ev": round(float(energies[-1]) * _RY_EV, 6) if energies else None,
        "functional": xc, "hybrid": hybrid, "spin_orbit": soc,
        "code": f"Quantum ESPRESSO pw.x {ver[1]}",
        "n_electrons": nel, "n_bands": nbnd,
        "n_kpoints": grab(r"number of k points=\s*(\d+)", int), "k_points": ks,
        "ecutwfc_ry": grab(r"kinetic-energy cutoff\s*=\s*([\d.]+)"),
        "pseudopotentials": pseudos,
        "composition": dict(Counter(atoms)),
        "wall_time": wall[-1].strip() if wall else None,
        "output_sha256": hashlib.sha256(raw).hexdigest(),
    }


def _component(parsed: Dict[str, Any]) -> str:
    if parsed["hybrid"]:
        return "hybrid_soc" if parsed["spin_orbit"] else "hybrid_nosoc"
    return "pbesol_soc" if parsed["spin_orbit"] else "pbesol_nosoc"


def _is_pbesol(functional: Optional[str]) -> bool:
    f = (functional or "").upper().replace(" ", "")
    return "PBESOL" in f or "PSX" in f or "SLA+PW+PSX+PSC" in f


# ----------------------------------------------------------------------------
# Collect
# ----------------------------------------------------------------------------

def _measured_controls() -> Dict[str, Dict[str, Any]]:
    from .gap_model import measured_gap_table

    out = {k: {"gap_ev": v["gap_ev"], "source": v["doi"] or v["url"], "benchmark": True} for k, v in measured_gap_table().items()}
    si = json.loads(CONTROLS_JSON.read_text(encoding="utf-8"))["silicon_measured_gap"]
    out["mp-149"] = {"gap_ev": si["gap_ev"], "source": si["doi"], "benchmark": False}
    return out


def _reduced(comp: Dict[str, int]) -> Dict[str, int]:
    g = math.gcd(*comp.values())
    return {k: v // g for k, v in sorted(comp.items())}


def _expand(paths: Sequence[str | Path], ids: Sequence[str]) -> Dict[str, List[Path]]:
    if len(paths) != len(ids):
        raise ValueError("give one candidate id for each path (repeat the id for several files)")
    groups: Dict[str, List[Path]] = {}
    for p, i in zip(paths, ids):
        p = Path(p)
        found = sorted(p.glob("*.out")) if p.is_dir() else [p]
        if not found:
            raise FileNotFoundError(f"no .out files in {p}")
        groups.setdefault(i, []).extend(found)
    return groups


def _collect_one(entry_id: str, files: Sequence[Path], is_control: bool, stored: Optional[Dict[str, Any]] = None) -> Dict[str, Any]:
    expected = _reduced(dict(Counter(s[0] for s in (stored or load_structure(entry_id))["sites"])))
    problems: List[str] = []
    runs: Dict[str, List[Dict[str, Any]]] = {}
    for f in files:
        try:
            r = parse_pw_output(f)
        except DFTParseError as exc:
            problems.append(str(exc))
            continue
        if not r["composition"] or _reduced(r["composition"]) != expected:
            raise ValueError(f"{f}: composition {r['composition']} is not {entry_id} {expected}")
        comp = _component(r)
        if comp.startswith("pbesol") and not _is_pbesol(r["functional"]):
            problems.append(f"{f.name}: functional is {r['functional']!r}, not PBEsol")
            continue
        if not r["converged"]:
            problems.append(f"{f.name}: not converged")
            continue
        known = {v["md5"] for s in pseudo_table()["sets"].values() for v in s["elements"].values()}
        if any(pp["md5"] not in known for pp in r["pseudopotentials"]) or not r["pseudopotentials"]:
            problems.append(f"{f.name}: pseudopotential not in {PSEUDO_JSON.name}")
            continue
        inp = f.with_suffix(".in")
        r["input_sha256"] = hashlib.sha256(inp.read_bytes()).hexdigest() if inp.exists() else None
        km = re.search(r"K_POINTS automatic\s*\n\s*(\d+) (\d+) (\d+)", inp.read_text(encoding="utf-8")) if inp.exists() else None
        r["k_mesh"] = [int(x) for x in km.groups()] if km else None
        runs.setdefault(comp, []).append(r)
    for comp, rs in runs.items():
        for r in rs:
            if r["calculation"] == "nscf" and not any(o["calculation"] == "scf" for o in rs):
                problems.append(f"{r['file']}: no converged self-consistent run given with it")
        runs[comp] = [r for r in rs if r["calculation"] == "scf" or any(o["calculation"] == "scf" for o in rs)]

    def densest(comp: str) -> Optional[Dict[str, Any]]:
        return max(runs.get(comp, []), key=lambda r: r["n_kpoints"], default=None)

    hyb, soc, nosoc = densest("hybrid_nosoc"), densest("pbesol_soc"), densest("pbesol_nosoc")
    nosoc_same = next((r for r in runs.get("pbesol_nosoc", []) if hyb and r["k_points"] and r["k_points"] == hyb["k_points"]), None)
    if soc:
        e_soc, e_ref = (next((r["total_energy_ev"] for r in runs.get(c, []) if r["total_energy_ev"]), None)
                        for c in ("pbesol_soc", "pbesol_nosoc"))
        n_atoms = sum(soc["composition"].values())
        if e_ref is not None and abs(e_soc - e_ref) / _RY_EV / n_atoms > MAX_SOC_ENERGY_SHIFT_RY:
            problems.append(f"PBEsol total energies with and without SOC differ by {abs(e_soc - e_ref) / _RY_EV:.1f} Ry: "
                            "a fully relativistic pseudopotential may be unsound, SOC gap ignored")
            soc = None
    comps = {
        "hybrid_nosoc_ev": hyb and hyb["gap_ev"],
        "pbesol_nosoc_same_mesh_ev": nosoc_same and nosoc_same["gap_ev"],
        "pbesol_soc_ev": soc and soc["gap_ev"],
        "pbesol_nosoc_densest_ev": nosoc and nosoc["gap_ev"],
    }
    needed = (hyb, nosoc_same, soc)
    best = None
    level = "NONE"
    usable = False
    if all(needed):
        if min(r["gap_ev"] for r in needed) <= 0:  # type: ignore[index]
            problems.append("a component has no gap (metallic or inverted bands), so the additive rule does not apply")
        else:
            best = round(hyb["gap_ev"] - (nosoc_same["gap_ev"] - soc["gap_ev"]), 4)  # type: ignore[index]
            level, usable = USABLE_LEVEL, True
            if best <= 0:
                best, level, usable = None, "NONE", False
                problems.append("the additive rule gives no gap")
    if best is None and (soc or nosoc):
        level = SEMILOCAL_LEVEL
        if is_control:
            best = (soc or nosoc)["gap_ev"]  # type: ignore[index]
    used = [r for r in (hyb, nosoc_same, soc, nosoc) if r]
    method = {
        USABLE_LEVEL: "screened hybrid without SOC, plus PBEsol SOC shift (dft_slice)",
        SEMILOCAL_LEVEL: f"PBEsol {'with' if soc else 'without'} SOC only (dft_slice); underestimates the gap",
        "NONE": "no usable gap",
    }[level]
    source, experimental = structure_that_was_run(entry_id, files, stored)
    return {
        "best_gap_ev": best, "gap_level": level, "usable_as_candidate_gap": usable, "method": method,
        "provenance": "COMPUTED_HERE", "sigma_ev": None, "components": comps,
        "code": sorted({r["code"] for r in used}),
        "structure_source": source, "experimental_geometry": experimental,
        "runs": [{k: v for k, v in r.items() if k not in ("k_points",)} for rs in runs.values() for r in rs],
        "problems": problems,
    }


def collect(paths: Sequence[str | Path], out_path: str | Path = DEFAULT_OUT, candidate_ids: Sequence[str] = ()) -> Dict[str, Any]:
    """Parse outputs (files or run folders, one id each) and write the results file.

    ``sigma_ev`` of usable entries is the RMSE of the usable benchmark controls against their
    measured gaps. It is left unset with fewer than three; silicon is reported, not counted, and
    neither is a control whose archived input is not the experimental structure.
    """
    measured = _measured_controls()
    results = {i: _collect_one(i, fs, i in measured) for i, fs in _expand(paths, candidate_ids).items()}
    controls: Dict[str, Any] = {}
    errors: List[float] = []
    for i, r in results.items():
        if i not in measured:
            continue
        m = measured[i]
        err = None if r["best_gap_ev"] is None else round(r["best_gap_ev"] - m["gap_ev"], 4)
        counted = bool(r["usable_as_candidate_gap"] and m["benchmark"] and r["experimental_geometry"] is not False)
        if counted:
            errors.append(float(err))  # type: ignore[arg-type]
        controls[i] = {
            "measured_gap_ev": m["gap_ev"], "measured_source": m["source"], "computed_gap_ev": r["best_gap_ev"],
            "gap_level": r["gap_level"], "error_ev": err, "counted_in_sigma": counted,
        }
    sigma = None
    if len(errors) >= MIN_CONTROLS_FOR_SIGMA:
        sigma = round(math.sqrt(sum(e * e for e in errors) / len(errors)), 4)
        for r in results.values():
            if r["usable_as_candidate_gap"]:
                r["sigma_ev"] = sigma
    payload = {
        "results": results, "controls": controls,
        "sigma": {
            "sigma_ev": sigma, "n_controls": len(errors),
            "basis": "RMSE of controls (COMPUTED_HERE vs LITERATURE)" if sigma is not None
            else f"not set: {len(errors)} usable benchmark controls, {MIN_CONTROLS_FOR_SIGMA} needed",
        },
    }
    out = Path(out_path)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(payload, indent=1) + "\n", encoding="utf-8")
    return payload


# ----------------------------------------------------------------------------
# Queue, pseudopotential download, benchmark
# ----------------------------------------------------------------------------

def queue() -> List[Tuple[int, str, str]]:
    """The pipeline's DFT queue as (atoms, id, formula), smallest cells first."""
    ids = json.loads(SUMMARY_JSON.read_text(encoding="utf-8"))["ranked_shortlist"]["dft_queue"]
    cache = _cache_entries()
    return sorted((cache[i]["nsites"], i, cache[i]["formula_pretty"]) for i in ids)


def fetch_pseudos(out_dir: str | Path) -> List[Path]:
    """Download the PseudoDojo archives, check their SHA-256, unpack one folder per set."""
    out = Path(out_dir)
    folders = []
    for name, s in pseudo_table()["sets"].items():
        folder = out / name
        folder.mkdir(parents=True, exist_ok=True)
        archive = out / s["archive"]
        if not archive.exists():
            for attempt in range(4):
                try:
                    with urllib.request.urlopen(s["url"], timeout=60) as resp:
                        archive.write_bytes(resp.read())
                    break
                except OSError:
                    if attempt == 3:
                        raise
                    time.sleep(10 * (attempt + 1))
        digest = hashlib.sha256(archive.read_bytes()).hexdigest()
        if digest != s["sha256"]:
            raise RuntimeError(f"{archive.name}: SHA-256 {digest} is not the recorded {s['sha256']}")
        with tarfile.open(archive) as tar:
            tar.extractall(folder, filter="data")
        for el, meta in s["elements"].items():
            if hashlib.md5((folder / f"{el}.upf").read_bytes()).hexdigest() != meta["md5"]:
                raise RuntimeError(f"{name}/{el}.upf does not match the recorded MD5")
        folders.append(folder)
    return folders


def benchmark(pseudo_root: str | Path, work_dir: str | Path, ranks: Sequence[int] = (4,), limit_s: float = 1800.0,
              ids: Sequence[str] = ("mp-149", "mp-2809")) -> Dict[str, Any]:
    """Time PBEsol self-consistent runs of silicon, then Sb2S3, and write runs/benchmark.json.

    CPU uses pw.x on PATH. A GPU build is timed only if PW_GPU names it. Each run stops after ``limit_s``.
    """
    builds = {"cpu": shutil.which(os.environ.get("PW", "pw.x"))}
    if os.environ.get("PW_GPU"):
        builds["gpu"] = shutil.which(os.environ["PW_GPU"])
    rows = []
    for entry_id in ids:
        folder = prepare([entry_id], work_dir, "pbesol_nosoc")["folders"][0]
        for device, exe in builds.items():
            for n in ([1] if device == "gpu" else ranks):
                row = {"id": entry_id, "device": device, "ranks": n, "seconds": None, "status": "pw.x not found"}
                if exe:
                    env = {**os.environ, "OMP_NUM_THREADS": "1",
                           "ESPRESSO_PSEUDO": str(Path(pseudo_root).resolve() / "pbesol_sr")}
                    out = folder / f"bench_{device}_{n}.out"
                    t0 = time.perf_counter()
                    try:
                        with out.open("w", encoding="utf-8") as fh:
                            rc = subprocess.run([*os.environ.get("MPIRUN", "mpirun").split(), "-np", str(n), exe, "-nk", str(n), "-in", "pbesol_nosoc.scf.in"],
                                                cwd=folder, env=env, stdout=fh, timeout=limit_s).returncode
                        row["seconds"] = round(time.perf_counter() - t0, 1)
                        row["status"] = "converged" if rc == 0 and parse_pw_output(out)["converged"] else "failed"
                    except subprocess.TimeoutExpired:
                        row["status"] = f"stopped after {limit_s:.0f} s"
                    except DFTParseError as exc:
                        row["status"] = f"failed: {exc}"
                rows.append(row)
    result = {"cpu_count": os.cpu_count(), "runs": rows}
    BENCHMARK_JSON.parent.mkdir(parents=True, exist_ok=True)
    BENCHMARK_JSON.write_text(json.dumps(result, indent=1) + "\n", encoding="utf-8")
    return result


# ----------------------------------------------------------------------------
# Command line
# ----------------------------------------------------------------------------

def main(argv: Optional[Sequence[str]] = None) -> int:
    ap = argparse.ArgumentParser(prog="python -m failsmart_matengine.dft_slice", description="DFT run kit")
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("queue", help="candidates to calculate, smallest cells first")
    p = sub.add_parser("pseudos", help="download and check the pseudopotentials")
    p.add_argument("--out", default="runs/pseudos")
    p = sub.add_parser("prepare", help="write run folders (starts nothing)")
    p.add_argument("ids", nargs="+")
    p.add_argument("--level", choices=LEVELS, required=True)
    p.add_argument("--out", default="runs")
    for flag in ("--k", "--k-dense", "--nq"):
        p.add_argument(flag, type=int, nargs=3)
    p.add_argument("--ecutwfc", type=float)
    p = sub.add_parser("parse", help="print what an output says")
    p.add_argument("path")
    p = sub.add_parser("collect", help="write the results file from ID=PATH pairs")
    p.add_argument("pairs", nargs="+", metavar="ID=PATH")
    p.add_argument("--out", default=str(DEFAULT_OUT))
    p = sub.add_parser("benchmark", help="time silicon, then Sb2S3")
    p.add_argument("--pseudos", default="runs/pseudos")
    p.add_argument("--work", default="runs/benchmark")
    p.add_argument("--ranks", type=int, nargs="+", default=[4])
    p.add_argument("--limit", type=float, default=1800.0, help="seconds allowed for each run")
    a = ap.parse_args(argv)
    if a.cmd == "queue":
        for n, i, f in queue():
            print(f"{n:4d}  {i:<12s} {f}")
    elif a.cmd == "pseudos":
        for f in fetch_pseudos(a.out):
            print(f)
    elif a.cmd == "prepare":
        for f in prepare(a.ids, a.out, a.level, k=a.k, k_dense=a.k_dense, nq=a.nq, ecutwfc=a.ecutwfc)["folders"]:
            print(f)
    elif a.cmd == "parse":
        print(json.dumps({k: v for k, v in parse_pw_output(a.path).items() if k != "k_points"}, indent=1))
    elif a.cmd == "collect":
        pairs = [x.split("=", 1) for x in a.pairs]
        r = collect([b for _, b in pairs], a.out, [i for i, _ in pairs])
        for i, v in r["results"].items():
            print(i, v["gap_level"], v["best_gap_ev"], v["components"], *v["problems"], sep=" | ")
        print("sigma:", r["sigma"])
    elif a.cmd == "benchmark":
        print(json.dumps(benchmark(a.pseudos, a.work, a.ranks, a.limit), indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
