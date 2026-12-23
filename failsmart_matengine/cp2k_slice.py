"""CP2K runs for large cells: native defects, competing phases, dielectric response and hybrid gap shifts.

CP2K uses a local basis, so a 112-atom cell costs seconds per step. The plane-wave kit (``dft_slice``) stays the
reference for small cells. This module writes inputs, corrects charged cells for their finite size and reads the
outputs. It never starts a calculation. How to run the inputs: ``docs/CP2K_RUN_KIT.md``.

    python -m failsmart_matengine.cp2k_slice CASE FOLDER

CASE is one of
    bulk, fieldx, fieldy, fieldz    the perfect cell, and the same cell in an electric field
    V_Se1_q+2, Sn_Ba2_q0            new species (V = vacancy), site, charge
    Se_i2_q0                        interstitial in the second-largest hole
    s211_V_Se1_q0                   the same in a 2 x 1 x 1 cell instead of 2 x 2 x 1
    mp-1253                         a competing phase from data/ba_sn_se_phases.json
    hyb:mp-1205419                  PBE and hybrid run of one supercell of a cached compound or control
    hyb:rx-V_Se1_q+2                PBE and hybrid run at a relaxed geometry from data/ba2snse4_defects.json
"""
from __future__ import annotations

import gzip
import itertools
import json
import re
import sys
import zlib
from collections import Counter
from functools import lru_cache
from math import gcd
from pathlib import Path
from typing import Any, Callable, Dict, List, Optional, Sequence, Tuple

import numpy as np

_REPO_ROOT = Path(__file__).resolve().parents[1]
PHASES_JSON = _REPO_ROOT / "data" / "ba_sn_se_phases.json"
DEFECTS_JSON = _REPO_ROOT / "data" / "ba2snse4_defects.json"
HOST_ID = "mp-1192595"
BOHR = 0.529177210903
HA = 27.211386245988
KB = 8.617333e-5
CHAIN = ("Ba", "Sn", "Se")
Atoms = List[Tuple[str, np.ndarray]]

# Valence electrons of the GTH pseudopotentials. Relaxations use 14 for tin (4d included). Hybrid runs use 4,
# because the auxiliary basis exists only for that one.
VALENCE = dict(Ba=10, Sn=4, Se=6, S=6, Sb=5, Bi=5, Cu=11, Ag=11, Sr=10, Ca=10, Zr=12, Zn=12, Ga=13, Ge=4, Pb=4, I=7,
               Br=7, Cl=7, O=6, Fe=16, Al=3, Mg=10, In=13, Si=4, Cd=12)
SITES = {"Ba1": 0, "Ba2": 4, "Sn1": 8, "Se1": 12, "Se2": 16, "Se3": 20, "Se4": 24}
HARD = {"O", "Cu", "Zn", "Ag", "Ga", "Fe", "In"}   # need the higher grid cutoff


# ----------------------------------------------------------------------------
# Cells
# ----------------------------------------------------------------------------

def supercell(lattice: Any, sites: Sequence[Sequence[Any]], reps: Sequence[int]) -> Tuple[np.ndarray, Atoms]:
    lat = np.array(lattice, dtype=float)
    atoms = [(s[0], (np.array(s[1:], dtype=float) + shift) / np.array(reps))
             for shift in itertools.product(*map(range, reps)) for s in sites]
    return lat * np.array(reps)[:, None], atoms


def repeats(lattice: Any, min_width: float) -> Tuple[int, int, int]:
    """Smallest repetition that makes the cell at least ``min_width`` angstrom wide in every direction."""
    widths = 1 / np.linalg.norm(np.linalg.inv(np.array(lattice, dtype=float)), axis=0)
    return tuple(int(np.ceil(min_width / w - 0.02)) for w in widths)  # type: ignore[return-value]


@lru_cache(maxsize=1)
def _host() -> Dict[str, Any]:
    from . import dft_slice

    return dft_slice.standard_primitive(dft_slice.load_structure(HOST_ID))


def host_cell(reps: Sequence[int] = (2, 2, 1)) -> Tuple[np.ndarray, Atoms]:
    return supercell(_host()["lattice"], _host()["sites"], reps)


def holes(lattice: np.ndarray, atoms: Atoms, n: int = 6) -> List[np.ndarray]:
    """The largest holes of the crystal, largest first: grid points far from every atom, allowing for ion size."""
    size = {"Ba": 1.4, "Sn": 0.7, "Se": 1.9}
    grid = np.stack(np.meshgrid(*[np.arange(0, 1, 1 / m) for m in (72, 78, 50)], indexing="ij"), -1).reshape(-1, 3)
    pos = np.array([p for _, p in atoms])
    room = np.full(len(grid), 99.0)
    for (el, p) in atoms:
        d = grid - p
        d -= np.round(d)
        room = np.minimum(room, np.linalg.norm(d @ lattice, axis=1) - size[el])
    found: List[Tuple[np.ndarray, np.ndarray]] = []
    for i in np.argsort(-room):
        around = np.sort(np.linalg.norm(((grid[i] - pos + 0.5) % 1 - 0.5) @ lattice, axis=1))[:10]
        if all(np.abs(around - other).max() > 0.25 for _, other in found):   # not a copy by symmetry
            found.append((grid[i], around))
        if len(found) == n:
            break
    return [g for g, _ in found]


@lru_cache(maxsize=1)
def _host_holes() -> List[np.ndarray]:
    return holes(*host_cell((1, 1, 1)))


def defect_cell(case: str, reps: Sequence[int] = (2, 2, 1)) -> Tuple[np.ndarray, Atoms, int, np.ndarray]:
    """Lattice, atoms, charge and position of the defect (fractional)."""
    m = re.fullmatch(r"([A-Z][a-z]?)_([A-Za-z]+\d)_q([+-]?\d)", case)
    if not m:
        raise ValueError(f"not a defect case: {case}")
    new, site, charge = m[1], m[2], int(m[3])
    lat, atoms = host_cell(reps)
    if site.startswith("i"):
        centre = _host_holes()[int(site[1:]) - 1] / np.array(reps)
        atoms = atoms + [(new, centre)]
    else:
        i = SITES[site]
        centre = atoms[i][1]
        atoms = [a for j, a in enumerate(atoms) if j != i] + ([] if new == "V" else [(new, centre)])
    # A small fixed random shift near the defect lets the structure break symmetry. Same for every charge.
    rng = np.random.default_rng(zlib.crc32(case.split("_q")[0].encode()))
    inv = np.linalg.inv(lat)
    out: Atoms = []
    for el, p in atoms:
        d = p - centre
        d -= np.round(d)
        out.append((el, p + rng.normal(0, 0.04, 3) @ inv if np.linalg.norm(d @ lat) < 4.5 else p))
    return lat, out, charge, centre


# ----------------------------------------------------------------------------
# Inputs
# ----------------------------------------------------------------------------

def _block(text: str) -> List[str]:
    return text.strip("\n").split("\n")


_HYBRID_XC = _block("""
   &XC_FUNCTIONAL
    &PBE
     SCALE_X 0.0
     SCALE_C 1.0
    &END
    &XWPBE
     SCALE_X -0.25
     SCALE_X0 1.0
     OMEGA 0.11
    &END
   &END
   &HF
    FRACTION 0.25
    &SCREENING
     EPS_SCHWARZ 1.0E-05
     SCREEN_ON_INITIAL_P TRUE
    &END
    &INTERACTION_POTENTIAL
     POTENTIAL_TYPE SHORTRANGE
     OMEGA 0.11
    &END
    &MEMORY
     MAX_MEMORY 2600
     EPS_STORAGE_SCALING 0.1
    &END
   &END
""")
_ADMM = _block("""
  &AUXILIARY_DENSITY_MATRIX_METHOD
   METHOD BASIS_PROJECTION
   ADMM_PURIFICATION_METHOD NONE
   EXCH_CORRECTION_FUNC PBEX
  &END
""")
_OT = _block("""
   &OT
    MINIMIZER DIIS
    PRECONDITIONER FULL_SINGLE_INVERSE
    ENERGY_GAP 0.05
   &END
   &OUTER_SCF
    EPS_SCF 1.0E-6
    MAX_SCF 15
   &END
""")
_METAL = _block("""
   ADDED_MOS 60
   &DIAGONALIZATION
    ALGORITHM STANDARD
   &END
   &MIXING
    METHOD BROYDEN_MIXING
    ALPHA 0.2
    NBROYDEN 8
   &END
   &SMEAR ON
    METHOD FERMI_DIRAC
    ELECTRONIC_TEMPERATURE [K] 300
   &END
""")
_RELAX = _block("""
&MOTION
 &GEO_OPT
  OPTIMIZER BFGS
  MAX_ITER 60
  MAX_FORCE 0.00045
  MAX_DR 5.0E-3
  RMS_DR 3.0E-3
  RMS_FORCE 3.0E-4
 &END
 &PRINT
  &RESTART_HISTORY OFF
  &END
 &END
&END MOTION
""")


def cp2k_input(lattice: np.ndarray, atoms: Atoms, name: str, *, relax: bool, charge: int = 0, valence: Dict[str, int],
               cutoff: int = 400, eps: str = "1.0E-11", metal: bool = False, hybrid: bool = False,
               potential_cube: bool = False, restart: Optional[str] = None, field: Optional[str] = None) -> str:
    """One CP2K input: PBE or screened hybrid at the gamma point, triple-zeta basis, fixed cell."""
    odd = (sum(valence[e] for e, _ in atoms) - charge) % 2
    t = ["&GLOBAL", f" PROJECT {name}", f" RUN_TYPE {'GEO_OPT' if relax else 'ENERGY'}", " PRINT_LEVEL MEDIUM",
         "&END GLOBAL", "&FORCE_EVAL", " METHOD QS", " &DFT", "  BASIS_SET_FILE_NAME BASIS_MOLOPT_UZH_2026.2",
         "  BASIS_SET_FILE_NAME BASIS_ADMM_UZH", "  POTENTIAL_FILE_NAME POTENTIAL_UZH_2026.2",
         f"  CHARGE {charge}", f"  MULTIPLICITY {1 + odd}"]
    t += ["  UKS"] if odd else []
    t += [f"  WFN_RESTART_FILE_NAME {restart}"] if restart else []
    t += ["  &MGRID", f"   CUTOFF {cutoff}", "   REL_CUTOFF 50", "   NGRIDS 5", "  &END",
          "  &QS", f"   EPS_DEFAULT {eps}", "   EXTRAPOLATION ASPC", "  &END"]
    t += ["  &PERIODIC_EFIELD", "   INTENSITY 0.0010", f"   POLARISATION {field}", "  &END"] if field else []
    t += ["  &SCF", f"   SCF_GUESS {'RESTART' if restart else 'ATOMIC'}", "   EPS_SCF 1.0E-6",
          f"   MAX_SCF {200 if metal else 30}", *(_METAL if metal else _OT), "  &END SCF", "  &XC"]
    t += _HYBRID_XC if hybrid else ["   &XC_FUNCTIONAL PBE", "   &END"]
    t += ["  &END XC", *(_ADMM if hybrid else []), "  &PRINT"]
    t += ["   &MOMENTS", "    PERIODIC .TRUE.", "    REFERENCE ZERO", "   &END"] if field else []
    t += ["   &MO_CUBES", f"    NHOMO {2 if potential_cube else 1}", f"    NLUMO {1 if metal else 4}",
          "    WRITE_CUBE .FALSE.", "   &END"]
    t += ["   &V_HARTREE_CUBE", "    STRIDE 6 6 6", "   &END"] if potential_cube else []
    t += ["   &MULLIKEN OFF", "   &END", "   &HIRSHFELD OFF", "   &END", "  &END PRINT", " &END DFT", " &SUBSYS", "  &CELL"]
    t += [f"   {n} " + " ".join(f"{x:.9f}" for x in v) for n, v in zip("ABC", lattice)]
    t += ["  &END", "  &COORD", "   SCALED"]
    t += [f"   {e} " + " ".join(f"{x:.9f}" for x in p) for e, p in atoms] + ["  &END"]
    for e in sorted({e for e, _ in atoms}):
        q = valence[e]
        t += [f"  &KIND {e}", f"   BASIS_SET ORB TZVP-MOLOPT-PBE-GTH-q{q}"]
        t += [f"   BASIS_SET AUX_FIT admm-dzp-q{q}"] if hybrid else []
        t += [f"   POTENTIAL GTH-PBE-q{q}", "  &END"]
    return "\n".join(t + [" &END SUBSYS", "&END FORCE_EVAL"] + (_RELAX if relax else [])) + "\n"


def write_case(case: str, folder: str | Path) -> List[Path]:
    """Write the input or inputs of one case (see the module description). Starts nothing."""
    out = Path(folder)
    out.mkdir(parents=True, exist_ok=True)
    texts: Dict[str, str] = {}
    if case.startswith("hyb:"):
        name = case[4:]
        charge, defect = 0, name.startswith("rx-")
        if defect:
            geo = json.loads(DEFECTS_JSON.read_text(encoding="utf-8"))["relaxed"][name[3:]]
            lat, charge = np.array(geo["lattice"]), geo["charge"]
            atoms = [(s[0], np.array(s[1:])) for s in geo["sites"]]
        else:
            from . import dft_slice

            s = dft_slice.standard_primitive(dft_slice.load_structure(name))
            lat, atoms = supercell(s["lattice"], s["sites"], repeats(s["lattice"], 10.0))
        for kind in ("pbe", "hse"):
            texts[f"{name}_{kind}"] = cp2k_input(
                lat, atoms, f"{name}_{kind}", relax=False, charge=charge, valence=VALENCE, eps="1.0E-12",
                cutoff=600 if HARD & {e for e, _ in atoms} else 400, hybrid=kind == "hse", potential_cube=defect,
                restart=f"{name}_pbe-RESTART.wfn" if kind == "hse" else None)
    else:
        valence = {**VALENCE, "Sn": 14}
        small = re.match(r"s(\d)(\d)(\d)_", case)
        reps = tuple(map(int, small.groups())) if small else (2, 2, 1)
        core = case[5:] if small else case
        if case.startswith("mp-"):
            p = json.loads(PHASES_JSON.read_text(encoding="utf-8"))[case]
            # Ba6Sn6Se13 has 100 atoms in a cell 9.4 angstrom wide, which is not doubled.
            lat, atoms = supercell(p["lattice"], p["sites"], repeats(p["lattice"], 9.0 if len(p["sites"]) == 100 else 11.0))
            texts[case] = cp2k_input(lat, atoms, case, relax=True, valence=valence, metal=p["formula"] in ("Ba", "Sn"))
        elif core == "bulk":
            lat, atoms = host_cell(reps)
            texts[case] = cp2k_input(lat, atoms, case, relax=True, valence=valence, potential_cube=True)
        elif case in ("fieldx", "fieldy", "fieldz"):
            lat, atoms = host_cell()
            axis = {"x": "1 0 0", "y": "0 1 0", "z": "0 0 1"}[case[-1]]
            texts[case] = cp2k_input(lat, atoms, case, relax=True, valence=valence, field=axis)
        else:
            lat, atoms, charge, centre = defect_cell(core, reps)
            texts[case] = cp2k_input(lat, atoms, case, relax=True, charge=charge, valence=valence, potential_cube=True)
            meta = json.dumps({"case": case, "charge": charge, "site_frac": [float(x) for x in centre]})
            (out / f"{case}.json").write_text(meta, encoding="utf-8")
    paths = []
    for name, text in texts.items():
        paths.append(out / f"{name}.inp")
        paths[-1].write_text(text, encoding="utf-8", newline="\n")
    return paths


# ----------------------------------------------------------------------------
# Finite-size correction of charged cells
# (Freysoldt, Neugebauer, Van de Walle, PRL 102, 016402, 2009; Kumagai, Oba, PRB 89, 195205, 2014)
# ----------------------------------------------------------------------------

def point_charge_potential(cell: Any, eps: np.ndarray, q: float, r: Optional[np.ndarray] = None) -> Any:
    """Potential (hartree) of a periodic point charge in an anisotropic dielectric, with zero average over the cell.

    ``cell`` and ``r`` in bohr. Without ``r``: the potential at the charge itself, its own part removed."""
    from scipy.special import erfc

    cell = np.asarray(cell, dtype=float)
    vol = abs(np.linalg.det(cell))
    rec = 2 * np.pi * np.linalg.inv(cell).T
    inv, root = np.linalg.inv(eps), np.sqrt(np.linalg.det(eps))
    g = 1.8 / vol ** (1 / 3) * np.sqrt(np.trace(eps) / 3)
    idx = np.stack(np.meshgrid(*[np.arange(-6, 7)] * 3, indexing="ij"), -1).reshape(-1, 3)
    kvec = idx[(idx != 0).any(axis=1)] @ rec
    k2 = np.einsum("ij,jk,ik->i", kvec, eps, kvec)
    out = []
    for x in np.zeros((1, 3)) if r is None else np.atleast_2d(r):
        far = (4 * np.pi / vol * np.cos(kvec @ x) * np.exp(-k2 / 4 / g**2) / k2).sum()
        v = idx @ cell + x
        d = np.sqrt(np.einsum("ij,jk,ik->i", v, inv, v))
        d = d[d > 1e-8]
        phi = far + (erfc(g * d) / d).sum() / root - np.pi / vol / g**2
        out.append(q * (phi - (2 * g / np.sqrt(np.pi) / root if r is None else 0.0)))
    return out[0] if r is None else np.array(out)


def lattice_correction(cell: Any, eps: np.ndarray, q: float) -> float:
    """Energy (eV) to add for the interaction of the charge with its periodic images."""
    return float(-0.5 * q * point_charge_potential(cell, eps, q) * HA) if q else 0.0


def read_cube(path: str | Path) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Cell (bohr), atom positions (bohr) and values of a cube file, gzipped or not."""
    opener: Callable[..., Any] = gzip.open if str(path).endswith("gz") else open
    with opener(path, "rt") as f:
        f.readline()
        f.readline()
        nat = int(f.readline().split()[0])
        axes = [f.readline().split() for _ in range(3)]
        n = [int(a[0]) for a in axes]
        cell = np.array([[float(x) for x in a[1:]] for a in axes]) * np.array(n)[:, None]
        pos = np.array([[float(x) for x in f.readline().split()[2:]] for _ in range(nat)])
        # CP2K prints negative numbers without a space in front.
        values = np.array(re.sub(r"(E[+-]\d+)-", r"\1 -", f.read()).split(), float).reshape(n)
    return cell, pos, values


def site_potentials(cell: np.ndarray, pos: np.ndarray, values: np.ndarray, width: float = 1.6) -> np.ndarray:
    """Potential averaged with a Gaussian of ``width`` bohr around each atom."""
    rec = 2 * np.pi * np.linalg.inv(cell).T
    coeff = np.fft.fftn(values).ravel() / values.size
    idx = np.stack(np.meshgrid(*[np.fft.fftfreq(n, 1 / n) for n in values.shape], indexing="ij"), -1).reshape(-1, 3)
    k = idx @ rec
    w = np.exp(-(k**2).sum(axis=1) * width**2 / 4)
    keep = w > 1e-7
    return np.array([(coeff[keep] * w[keep] * np.exp(1j * (k[keep] @ p))).sum().real for p in pos])


def potential_offset(bulk_cube: Any, defect_cube: Any, centre_frac: Sequence[float], eps: np.ndarray, q: float) -> Tuple[float, float]:
    """Shift (eV) of the electron potential far from the defect, point-charge part removed, and its spread."""
    _, pb, vb = bulk_cube
    cell, pd, vd = defect_cube
    inv = np.linalg.inv(cell)

    def nearest(d: np.ndarray) -> np.ndarray:
        f = d @ inv
        return (f - np.round(f)) @ cell

    centre = np.array(centre_frac) @ cell
    dist = np.linalg.norm(nearest(pd - centre), axis=1)
    far = np.where(dist > 0.7 * dist.max())[0]
    twin = [int(np.argmin(np.linalg.norm(nearest(pb - pd[i]), axis=1))) for i in far]
    d = site_potentials(cell, pd[far], vd) - site_potentials(cell, pb[twin], vb)
    if q:   # CP2K gives the potential energy of an electron, which is minus the electrostatic potential
        d = d + point_charge_potential(cell, eps, q, nearest(pd[far] - centre))
    return float(d.mean() * HA), float(d.std() * HA)


# ----------------------------------------------------------------------------
# Outputs
# ----------------------------------------------------------------------------

def read_output(text: str, input_text: str) -> Dict[str, Any]:
    """Energies (eV), gap, highest occupied level, composition and charge of one run."""
    energies = [float(x) * HA for x in re.findall(r"ENERGY\| Total FORCE_EVAL \( QS \) energy \[hartree\]\s+(-?\d+\.\d+)", text)]
    last = energies[-5:]
    relax = "RUN_TYPE GEO_OPT" in input_text
    done = "GEOMETRY OPTIMIZATION COMPLETED" in text if relax else "PROGRAM ENDED AT" in text
    gaps = re.findall(r"HOMO - LUMO gap \[eV\] :\s+(-?\d+\.\d+)", text)
    levels = re.findall(r"Fermi Energy \[eV\] :\s+(-?\d+\.\d+)", text)   # with OT: the highest occupied level
    return {
        "energy_ev": energies[-1] if energies else None, "steps": len(energies),
        "status": "CONVERGED" if done and energies and "SCF run NOT converged" not in text
        # A run stopped by the time limit whose last five energies agree to 10 meV is used, and labelled.
        else "STOPPED_FLAT" if relax and len(energies) > 12 and max(last) - min(last) < 0.01 else "INCOMPLETE",
        "gap_ev": float(gaps[-1]) if gaps else None, "highest_occupied_ev": float(levels[-1]) if levels else None,
        "charge": int(re.search(r"CHARGE (-?\d+)", input_text)[1]),  # type: ignore[index]
        "composition": dict(Counter(re.findall(r"^   ([A-Z][a-z]?) -?\d", input_text.split("SCALED\n")[1], re.M))),
    }


def dielectric_column(text: str, cell: np.ndarray, field: float = 0.001) -> Tuple[np.ndarray, np.ndarray]:
    """Columns of the electronic (atoms fixed) and static (relaxed) dielectric tensor from one finite-field run."""
    dip = np.array([[float(x) for x in m] for m in re.findall(r"X=\s+(\S+) Y=\s+(\S+) Z=\s+(\S+)", text)]) / 2.541746
    quantum = np.linalg.inv(cell)
    path, ref = [], np.zeros(3)
    for d in dip:   # the dipole is defined up to lattice vectors; follow it from one step to the next
        ref = d - np.round((d - ref) @ quantum) @ cell
        path.append(ref)
    scale = 4 * np.pi / abs(np.linalg.det(cell)) / field
    return path[0] * scale, path[-1] * scale


# ----------------------------------------------------------------------------
# Thermodynamics
# ----------------------------------------------------------------------------

def formation_energy(energy: float, comp: Dict[str, int], per_atom: Dict[str, float]) -> Tuple[Dict[str, int], float]:
    """Reduced formula and formation energy per formula unit."""
    n = gcd(*comp.values())
    return {k: v // n for k, v in comp.items()}, (energy - sum(v * per_atom[k] for k, v in comp.items())) / n


def stability_vertices(host: Tuple[Dict[str, int], float], phases: Sequence[Tuple[str, Dict[str, int], float]]) -> List[Dict[str, Any]]:
    """Corners of the range of chemical potentials (eV, relative to the elements) in which the host is stable."""
    vec = lambda c: np.array([c.get(x, 0) for x in CHAIN], dtype=float)  # noqa: E731
    rows = [(n, vec(c), h) for n, c, h in phases] + [(e, vec({e: 1}), 0.0) for e in CHAIN]
    out = []
    for a, b in itertools.combinations(rows, 2):
        m = np.array([vec(host[0]), a[1], b[1]])
        if abs(np.linalg.det(m)) < 1e-9:
            continue
        mu = np.linalg.solve(m, [host[1], a[2], b[2]])
        if all(r[1] @ mu <= r[2] + 1e-6 for r in rows):
            out.append({"with": [a[0], b[0]], "mu_ev": {e: round(float(x), 4) for e, x in zip(CHAIN, mu)}})
    return out


def neutral_fermi_level(energies: Callable[[float], Dict[Tuple[str, int], float]], sites_per_cm3: Dict[str, float], gap: float,
                        temperature: float, electron_mass: float, hole_mass: float) -> Dict[str, Any]:
    """Fermi level (eV above the valence band) at which charges balance, and the concentrations (per cm3) there."""
    kt = KB * temperature
    nc, nv = (2.5094e19 * (m * temperature / 300) ** 1.5 for m in (electron_mass, hole_mass))

    def at(level: float) -> Tuple[float, Dict[Tuple[str, int], float]]:
        d = {k: sites_per_cm3[k[0]] * np.exp(-min(e / kt, 600.0)) for k, e in energies(level).items()}
        return nv * np.exp(-level / kt) - nc * np.exp((level - gap) / kt) + sum(k[1] * v for k, v in d.items()), d

    lo, hi = -0.5, gap + 0.5
    for _ in range(80):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if at(mid)[0] > 0 else (lo, mid)
    return {"fermi_ev": lo, "holes": nv * np.exp(-lo / kt), "electrons": nc * np.exp((lo - gap) / kt), "defects": at(lo)[1]}


def main(argv: Optional[Sequence[str]] = None) -> int:
    args = list(sys.argv[1:] if argv is None else argv)
    if len(args) != 2:
        print(__doc__)
        return 2
    for p in write_case(*args):
        print(p)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
