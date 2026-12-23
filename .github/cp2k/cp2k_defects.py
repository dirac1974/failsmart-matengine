"""CP2K inputs for Ba2SnSe4 supercells (PBE, GTH, MOLOPT-UZH). python cp2k_defects.py CASE OUT [key=value ...]"""
import json, sys
from pathlib import Path
import numpy as np

VAL = {"Ba": 10, "Sn": 4, "Se": 6}

def bulk(entry="mp-1192595", reps=(2, 2, 1), root=None):
    from failsmart_matengine import dft_slice as d
    s = d.standard_primitive(d.load_structure(entry))
    L = np.array(s["lattice"]); atoms = []
    for i in range(reps[0]):
        for j in range(reps[1]):
            for k in range(reps[2]):
                for x in s["sites"]:
                    atoms.append((x[0], (np.array(x[1:]) + [i, j, k]) / reps))
    return L * np.array(reps)[:, None], atoms

def text(L, atoms, name, run="ENERGY", charge=0, uks=False, mult=None, basis="DZVP", cutoff=400, rel=50, solver="OT",
         maxiter=60, hse=False, schwarz=1e-6, initp=False, aux='dzp', sn="q4", extra_mos=0, max_force=4.5e-4, kpts=None, cube=False, restart=None, walltime=None, val=VAL):
    val = dict(val); 
    if sn == "q14": val["Sn"] = 14
    ne = sum(val[a[0]] for a in atoms if not a[0].startswith("X")) - charge
    if mult is None: mult = 1 + ne % 2
    if mult > 1: uks = True
    fam = "HYB" if False else "GGA"
    L_ = ["&GLOBAL", f" PROJECT {name}", f" RUN_TYPE {run}", " PRINT_LEVEL MEDIUM"] + ([f" WALLTIME {walltime}"] if walltime else []) + ["&END GLOBAL", "&FORCE_EVAL", " METHOD QS", " &DFT",
      "  BASIS_SET_FILE_NAME BASIS_MOLOPT_UZH_2026.2", "  BASIS_SET_FILE_NAME BASIS_ADMM_UZH", "  POTENTIAL_FILE_NAME POTENTIAL_UZH_2026.2",
      f"  CHARGE {charge}", f"  MULTIPLICITY {mult}"] + (["  UKS"] if uks else []) + ([f"  WFN_RESTART_FILE_NAME {restart}"] if restart else []) + [
      "  &MGRID", f"   CUTOFF {cutoff}", f"   REL_CUTOFF {rel}", "   NGRIDS 5", "  &END", "  &QS", f"   EPS_DEFAULT {'1.0E-12' if hse or kpts else '1.0E-11'}", "   EXTRAPOLATION " + ("USE_GUESS" if kpts else "ASPC"), "  &END"]
    if kpts: L_ += ["  &KPOINTS", f"   SCHEME MONKHORST-PACK {kpts}" if len(kpts.split())==3 else f"   SCHEME {kpts}", "   FULL_GRID .FALSE.", "   SYMMETRY .FALSE.", "  &END"]
    L_ += ["  &SCF", f"   SCF_GUESS {'RESTART' if restart else 'ATOMIC'}", "   EPS_SCF 1.0E-6", f"   MAX_SCF {30 if solver=='OT' else 200}"]
    if solver == "OT":
        L_ += ["   &OT", "    MINIMIZER DIIS", "    PRECONDITIONER FULL_SINGLE_INVERSE", "    ENERGY_GAP 0.05", "   &END", "   &OUTER_SCF", "    EPS_SCF 1.0E-6", "    MAX_SCF 15", "   &END"]
    else:
        L_ += [f"   ADDED_MOS {extra_mos or 60}", "   &DIAGONALIZATION", "    ALGORITHM STANDARD", "   &END", "   &MIXING", "    METHOD BROYDEN_MIXING", "    ALPHA 0.2", "    NBROYDEN 8", "   &END"]
        if solver == "SMEAR": L_ += ["   &SMEAR ON", "    METHOD FERMI_DIRAC", "    ELECTRONIC_TEMPERATURE [K] 300", "   &END"]
    L_ += ["  &END SCF", "  &XC"]
    if hse:
        L_ += ["   &XC_FUNCTIONAL", "    &PBE", "     SCALE_X 0.0", "     SCALE_C 1.0", "    &END", "    &XWPBE", "     SCALE_X -0.25", "     SCALE_X0 1.0", "     OMEGA 0.11", "    &END", "   &END",
               "   &HF", "    FRACTION 0.25", "    &SCREENING", f"     EPS_SCHWARZ {schwarz:.1E}", f"     SCREEN_ON_INITIAL_P {str(initp).upper()}", "    &END", "    &INTERACTION_POTENTIAL", "     POTENTIAL_TYPE SHORTRANGE", "     OMEGA 0.11", "    &END", "    &MEMORY", "     MAX_MEMORY 2600", "     EPS_STORAGE_SCALING 0.1", "    &END", "   &END"]
    else: L_ += ["   &XC_FUNCTIONAL PBE", "   &END"]
    L_ += ["  &END XC"]
    if hse: L_ += ["  &AUXILIARY_DENSITY_MATRIX_METHOD", "   METHOD BASIS_PROJECTION", "   ADMM_PURIFICATION_METHOD NONE", "   EXCH_CORRECTION_FUNC PBEX", "  &END"]
    L_ += ["  &PRINT", "   &MO_CUBES", f"    NHOMO {2 if cube else 1}", f"    NLUMO {4 if solver=='OT' else 1}", "    WRITE_CUBE .FALSE.", "   &END"]
    L_ += ["   &V_HARTREE_CUBE", "    STRIDE 6 6 6", "   &END"] if cube else []
    L_ += ["   &MULLIKEN OFF", "   &END", "   &HIRSHFELD OFF", "   &END", "  &END PRINT", " &END DFT", " &SUBSYS", "  &CELL"] + [f"   {n} " + " ".join(f"{x:.9f}" for x in v) for n, v in zip("ABC", L)] + ["  &END", "  &COORD", "   SCALED"]
    L_ += ["   %s %s" % (a, " ".join(f"{x:.9f}" for x in p)) for a, p in atoms] + ["  &END"]
    for e in sorted({a[0] for a in atoms}):
        q = val[e]
        L_ += [f"  &KIND {e}", f"   BASIS_SET ORB {basis}-MOLOPT-PBE-GTH-q{q}"] + ([f"   BASIS_SET AUX_FIT admm-{aux}-q{q}"] if hse else []) + [f"   POTENTIAL GTH-PBE-q{q}", "  &END"]
    L_ += [" &END SUBSYS"] 
    if run == "CELL_OPT": L_ += [" STRESS_TENSOR ANALYTICAL"]
    L_ += ["&END FORCE_EVAL"]
    if run in ("GEO_OPT", "CELL_OPT"):
        L_ += ["&MOTION", f" &{run}", "  OPTIMIZER BFGS", f"  MAX_ITER {maxiter}", f"  MAX_FORCE {max_force}", "  MAX_DR 5.0E-3", "  RMS_DR 3.0E-3", "  RMS_FORCE 3.0E-4", " &END", " &PRINT", "  &RESTART_HISTORY OFF", "  &END", " &END", "&END MOTION"]
    return "\n".join(L_) + "\n"

if __name__ == "__main__":
    pass
