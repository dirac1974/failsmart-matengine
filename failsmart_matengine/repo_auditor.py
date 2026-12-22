"""Repository consistency auditor: `python -m failsmart_matengine.repo_auditor`.

Checks that committed files agree with each other: the pipeline summary with its own parts, its
input decks and the README results block; the synthetic v2 pilot with its database; Markdown with
the rendering rules. Numbers from a run of the live funnel are never pinned here (lesson L8).

A pass means the files are consistent. It says nothing about whether the physics is right.
"""

import json
import os
import re
import sqlite3
import sys
from pathlib import Path
from typing import Any, Dict, List, Optional, Set, Tuple


class RepoConsistencyAuditor:
    """Consistency checks between committed files."""

    def __init__(self, repo_root: Optional[Path] = None):
        self.root = repo_root or Path(__file__).resolve().parent.parent

        # v2.0 Artifact Paths
        self.summary_json_path = self.root / "tests" / "fixtures" / "v2_pilot" / "pilot_campaign_summary.json"
        self.db_path = self.root / "data" / "failure_memory.db"
        self.qe_dir = self.root / "tests" / "fixtures" / "v2_pilot" / "qe_hse06_soc_decks"  # HSE06+SOC not run

        # v3.0 Artifact Paths
        self.live_summary_json_path = self.root / "outputs" / "live_mp_discovery_summary.json"
        self.live_db_path = self.root / "data" / "mp_live_failure_memory.db"
        self.priors_json_path = self.root / "data" / "negative_synthesis_priors.json"
        self.mp_live_qe_dir = self.root / "outputs" / "mp_live_qe_decks"

        # Documentation Paths
        self.readme_path = self.root / "README.md"

        self.summary_data: Dict[str, Any] = {}
        self.live_summary_data: Dict[str, Any] = {}
        self.priors_data: Dict[str, Any] = {}
        self.db_records: Dict[str, Dict[str, Any]] = {}
        self.audit_log: List[str] = []


    def log(self, message: str) -> None:
        self.audit_log.append(message)
        print(message)

    # =========================================================================
    # v2.0 Cross-Checks
    # =========================================================================

    def load_summary_json(self) -> None:
        """Load and validate JSON structure for v2.0 campaign."""
        self.log(f"-> Loading {self.summary_json_path} ...")
        assert self.summary_json_path.exists(), f"Missing {self.summary_json_path}"
        with open(self.summary_json_path, "r", encoding="utf-8") as f:
            self.summary_data = json.load(f)

        assert "funnel_counts" in self.summary_data
        assert "finalists" in self.summary_data
        assert "all_campaign_records" in self.summary_data
        assert "ledger_entries" in self.summary_data

        counts = self.summary_data["funnel_counts"]
        assert counts["stage1_generated"] == 20, f"Expected stage1_generated == 20, got {counts['stage1_generated']}"
        assert (
            counts["stage2_hull_stable"] == 17
        ), f"Expected stage2 == 17, got {counts.get('stage2_hull_stable')}"
        assert counts["stage3_manufacturable"] == 12, f"Expected stage3 == 12, got {counts['stage3_manufacturable']}"
        assert (
            counts["gate_a_promoted_to_dft"] == 8
        ), f"Expected gate_a == 8, got {counts['gate_a_promoted_to_dft']}"
        assert (
            counts["stage4_5_prescreen_finalists"] == 5
        ), f"Expected finalists == 5, got {counts['stage4_5_prescreen_finalists']}"
        assert (
            counts["redundancy_verifications_passed"] == 20
        ), f"Expected redundancy passed == 20, got {counts['redundancy_verifications_passed']}"

        assert len(self.summary_data["finalists"]) == 5, f"Expected 5 finalists, got {len(self.summary_data['finalists'])}"
        assert (
            len(self.summary_data["all_campaign_records"]) == 20
        ), f"Expected 20 campaign records, got {len(self.summary_data['all_campaign_records'])}"
        assert (
            len(self.summary_data["ledger_entries"]) == 23
        ), f"Expected 23 ledger entries, got {len(self.summary_data['ledger_entries'])}"
        self.log("   [OK] pilot_campaign_summary.json loaded and v2.0 structural counts verified (20 -> 17 -> 12 -> 8 -> 5).")

    def load_sqlite_db(self) -> None:
        """Load and validate failure_memory.db records (23 total)."""
        self.log(f"-> Auditing SQLite database: {self.db_path} ...")
        assert self.db_path.exists(), f"Missing {self.db_path}"
        conn = sqlite3.connect(self.db_path)
        conn.row_factory = sqlite3.Row
        cursor = conn.cursor()

        cursor.execute("SELECT * FROM material_evaluations")
        rows = cursor.fetchall()
        assert len(rows) == 23, f"Expected 23 entries in DB, found {len(rows)}"

        for r in rows:
            d = dict(r)
            self.db_records[d["candidate_id"]] = d
        conn.close()

        # Cross-check DB rows with JSON ledger entries
        json_entries = {e["candidate_id"]: e for e in self.summary_data["ledger_entries"]}
        assert set(self.db_records.keys()) == set(json_entries.keys()), "Candidate IDs mismatch between DB and JSON"

        for cid, db_rec in self.db_records.items():
            j_rec = json_entries[cid]
            assert db_rec["formula_reduced"] == j_rec["formula_reduced"], (
                f"Formula mismatch for {cid}: DB={db_rec['formula_reduced']} vs JSON={j_rec['formula_reduced']}"
            )
            assert db_rec["stage_reached"] == j_rec["stage_reached"]
            assert db_rec["status"] == j_rec["status"]
            assert db_rec["primary_failure_mode"] == j_rec["primary_failure_mode"]

            assert "composition_embedding" in db_rec, f"Missing composition_embedding column in DB for {cid}"
            for num_col in [
                "e_above_hull_mev",
                "omega_min_heuristic_thz",
                "rxn_temp_celsius",
                "active_layer_cost_usd_m2",
                "gap_est_indirect_ev",
                "slme_percent",
                "tandem_4t_efficiency_percent",
            ]:
                v_db = db_rec[num_col]
                v_json = j_rec[num_col]
                if v_json is None:
                    assert v_db is None, f"{cid} {num_col} mismatch: DB={v_db} vs JSON=None"
                else:
                    assert abs(float(v_db) - float(v_json)) < 1e-4, (
                        f"{cid} {num_col} numerical discrepancy: DB={v_db} vs JSON={v_json}"
                    )

        self.log("   [OK] SQLite failure_memory.db matches JSON ledger_entries 100% across all 23 entries.")

    def audit_qe_decks(self) -> None:
        """Audit Quantum ESPRESSO decks and CIF files for the 5 v2.0 finalists."""
        self.log(f"-> Auditing Quantum ESPRESSO decks in {self.qe_dir} ...")
        assert self.qe_dir.exists(), f"Missing {self.qe_dir}"

        finalists = {f["candidate"]["candidate_id"]: f for f in self.summary_data["finalists"]}
        assert len(finalists) == 5, f"Expected 5 finalists, got {len(finalists)}"

        deck_files = sorted(os.listdir(self.qe_dir))
        assert len(deck_files) == 10, f"Expected 10 files in {self.qe_dir}, found {len(deck_files)}: {deck_files}"

        for cid, fin in finalists.items():
            cand = fin["candidate"]
            formula = cand["formula_reduced"]
            expected_nat = cand["nsites_unit_cell"]
            expected_ntyp = len(cand["elements"])

            cif_file = self.qe_dir / f"{cid}_{formula}.cif"
            in_file = self.qe_dir / f"{cid}_{formula}_hse06_soc.in"  # HSE06+SOC not run

            assert cif_file.exists(), f"Missing CIF deck: {cif_file}"
            assert in_file.exists(), f"Missing QE input deck: {in_file}"

            cif_text = cif_file.read_text(encoding="utf-8")
            assert f"data_{formula}" in cif_text, f"CIF header missing formula {formula} in {cif_file}"

            in_text = in_file.read_text(encoding="utf-8")
            assert f"Candidate: {cid} ({formula})" in in_text, f"Candidate header missing in {in_file}"
            assert f"prefix = '{formula.lower()}'" in in_text, f"Prefix mismatch in {in_file}"
            assert f"nat = {expected_nat}" in in_text, f"nat != {expected_nat} in {in_file}"
            assert f"ntyp = {expected_ntyp}" in in_text, f"ntyp != {expected_ntyp} in {in_file}"
            assert cand["space_group_symbol"] in in_text, f"Space group {cand['space_group_symbol']} missing in {in_file}"
            assert "CELL_PARAMETERS (angstrom)" in in_text, f"Missing CELL_PARAMETERS (angstrom) in {in_file}"
            assert "ATOMIC_POSITIONS (crystal)" in in_text, f"Missing ATOMIC_POSITIONS (crystal) in {in_file}"

            in_species = False
            species_found = []
            for line in in_text.splitlines():
                if "ATOMIC_SPECIES" in line:
                    in_species = True
                    continue
                if in_species:
                    if line.startswith("CELL_PARAMETERS") or line.strip() == "":
                        in_species = False
                    else:
                        parts = line.split()
                        if len(parts) >= 2:
                            elem = parts[0]
                            mass = float(parts[1])
                            species_found.append((elem, mass))
                            assert abs(mass - 1.0) > 1e-2, (
                                f"Dummy mass 1.000 found for {elem} in {in_file}: mass={mass}"
                            )
                            assert mass > 14.0, f"Unphysical mass for {elem} in {in_file}: {mass}"

            assert len(species_found) == expected_ntyp, (
                f"Expected {expected_ntyp} species in {in_file}, found {len(species_found)}"
            )

        self.log("   [OK] All 5 v2.0 finalists possess valid, synchronized CIF & Quantum ESPRESSO decks with IUPAC atomic masses.")

    # =========================================================================
    # v3.0 Cross-Checks
    # =========================================================================

    def load_live_mp_summary_json(self) -> None:
        """Load and validate JSON structure for live MP discovery v3.0."""
        self.log(f"-> Loading {self.live_summary_json_path} ...")
        assert self.live_summary_json_path.exists(), f"Missing {self.live_summary_json_path}"
        with open(self.live_summary_json_path, "r", encoding="utf-8") as f:
            self.live_summary_data = json.load(f)

        assert "funnel_counts" in self.live_summary_data
        assert "finalists" in self.live_summary_data
        assert "cross_layer_4t_tandem_pairs" in self.live_summary_data
        assert "all_mp_records" in self.live_summary_data

        s = self.live_summary_data
        counts, records, finalists = s["funnel_counts"], s["all_mp_records"], s["finalists"]

        # Funnel counts restate the records
        by_id = {r["candidate"]["candidate_id"]: r for r in records}
        fin_ids = [f["candidate"]["candidate_id"] for f in finalists]
        promoted = {cid for cid, r in by_id.items() if r["status"] == "PROMOTED"}
        assert len(by_id) == len(records) == counts["stage1_live_mp_ingested"], "record count"
        cached = json.loads((self.root / "data" / "mp_live_candidates_cache.json").read_text(encoding="utf-8"))
        assert set(by_id) == {str(r["mp_id"]) for r in cached}, "every cached compound must be screened"
        assert len(set(fin_ids)) == len(fin_ids) and set(fin_ids) == promoted, "finalists are the promoted records"
        n_fin = counts["stage4_5_prescreen_finalists"]
        n_top, n_bot = counts["top_active_glass_finalists"], counts["bottom_ir_scavenger_finalists"]
        assert len(finalists) == n_fin and n_top + n_bot == n_fin, "finalist counts"
        assert counts["redundancy_verifications_passed"] == len(records)
        assert sum(s["failure_mode_breakdown"].values()) == len(records) - n_fin

        # Shortlist rows restate the records; queue, scorecards and shortlist cover the same compounds
        shortlist = s["ranked_shortlist"]
        rows = {r["candidate_id"]: r for r in shortlist["not_excluded"]}
        assert set(rows) == promoted, "shortlist rows are the promoted records"
        for cid, row in rows.items():
            elec = by_id[cid]["electronics"]
            assert row["gap_ev"] == elec["gap_est_indirect_ev"], f"{cid}: gap"
            assert row["window_probability"] == elec["window_probability"], f"{cid}: window probability"
            assert row["screening_flags"] == by_id[cid]["screening_flags"], f"{cid}: flags"
        queue = shortlist["dft_queue"]
        assert len(set(queue)) == len(queue)
        assert set(queue) == {cid for cid, r in rows.items() if r["gap_basis"] == "HEURISTIC"}, "queue membership"
        assert {c["candidate_id"] for c in s["scorecards"]} == promoted, "one scorecard per shortlist entry"

        # Only strong evidence rejects
        from .methodology_checks import gate_audit

        audit = gate_audit(s)
        assert audit["rejected_on_weak_evidence"] == 0 and not audit["unregistered_modes"], str(audit["gates"])

        for r in records:
            cid = r["candidate"]["candidate_id"]
            assert r["redundancy_verification"]["passed_all_redundancy_checks"] is True, cid
            named = r["stability"]["competing_hull_phases"] + (r.get("synthesis") or {}).get("competing_impurity_sinks", [])
            assert not any("unknown" in p.lower() for p in named), f"{cid}: unnamed competing phase"

        from . import __version__
        assert s.get("version") == __version__, f"summary version {s.get('version')} != {__version__}"

        # Per-finalist reports, and device models on the same set of exemplar pairs
        for key in ("spring_and_migration_reports", "lab_synthesis_and_defect_dossiers", "phase11a_synthesis_contact_dossiers"):
            assert {r["candidate_id"] for r in s[key]} == promoted, key
        k = s["device_model_exemplars_per_layer"]
        pairs = {p["pair_id"] for p in s["cross_layer_4t_tandem_pairs"]}
        assert len(pairs) == min(n_top, k) * min(n_bot, k), "exemplar pair count"
        for key in ("coherent_tmm_4t_stacks", "graded_arc_techno_economic_stacks",
                    "real_world_lcoe_stress_test_stacks", "phase10_bifacial_and_string_dossiers"):
            assert {p["pair_id"] for p in s[key]} == pairs, key
        p11b = s["phase11b_realistic_commercialization_dossiers"]
        assert {p["pair_id"] for p in p11b} <= pairs
        for p in p11b:
            assert p["demonstrated_2l_mono_pce_percent"] < p["ceiling_2l_mono_pce_percent"] < p["radiative_2l_mono_pce_percent"]

        self.log(f"   [OK] pipeline summary is consistent: {len(records)} screened, {n_fin} not excluded, {len(pairs)} example pairs.")

    def audit_negative_synthesis_priors(self) -> None:
        """Audit LBNL 80k solid-state recipes and A-Lab precursor genome negative priors."""
        self.log(f"-> Auditing negative synthesis priors: {self.priors_json_path} ...")
        assert self.priors_json_path.exists(), f"Missing {self.priors_json_path}"
        with open(self.priors_json_path, "r", encoding="utf-8") as f:
            self.priors_data = json.load(f)

        prov = self.priors_data.get("dataset_provenance", {})
        lbnl = prov.get("lbnl_80k_impurity_dataset") or prov.get("lbnl_solid_state_impurity_dataset", {})
        alab = prov.get("alab_precursor_genome") or prov.get("alab_precursor_genome_dataset", {})

        assert lbnl.get("total_recipes") == 80806, f"Expected 80,806 LBNL recipes, got {lbnl.get('total_recipes')}"
        assert lbnl.get("phase_impure_failed_recipes") == 18869, f"Expected 18,869 impure recipes, got {lbnl.get('phase_impure_failed_recipes')}"

        assert alab.get("total_pairwise_reactions") == 1035, f"Expected 1,035 A-Lab reactions, got {alab.get('total_pairwise_reactions')}"
        assert alab.get("negative_or_stalled_reactions") == 892, f"Expected 892 negative/stalled reactions, got {alab.get('negative_or_stalled_reactions')}"

        chemsys_priors = self.priors_data.get("chemsys_impurity_priors", {})
        assert len(chemsys_priors) >= 4000, f"Expected >= 4,000 chemsys impurity priors, got {len(chemsys_priors)}"

        self.log(f"   [OK] negative_synthesis_priors.json verified: 80,806 LBNL recipes (18,869 impure), 1,035 A-Lab reactions (892 stalled), {len(chemsys_priors)} chemsys.")

    def audit_mp_live_qe_decks(self) -> None:
        """Audit Quantum ESPRESSO decks and CIF files for the shortlisted compounds."""
        self.log(f"-> Auditing live MP Quantum ESPRESSO decks in {self.mp_live_qe_dir} ...")
        assert self.mp_live_qe_dir.exists(), f"Missing {self.mp_live_qe_dir}"

        deck_files = sorted(os.listdir(self.mp_live_qe_dir))

        finalists_by_id = {f["candidate"]["candidate_id"]: f for f in self.live_summary_data["finalists"]}
        assert len(deck_files) == 2 * len(finalists_by_id), "one input deck and one CIF per finalist, nothing else"

        for cid, fin in finalists_by_id.items():
            cand = fin["candidate"]
            formula = cand["formula_reduced"]
            expected_nat = cand["nsites_unit_cell"]
            expected_ntyp = len(cand["elements"])

            cif_file = self.mp_live_qe_dir / f"{cid}_{formula}.cif"
            in_file = self.mp_live_qe_dir / f"{cid}_{formula}_hse06_soc.in"  # HSE06+SOC not run

            assert cif_file.exists(), f"Missing live MP CIF deck: {cif_file}"
            assert in_file.exists(), f"Missing live MP QE input deck: {in_file}"

            cif_text = cif_file.read_text(encoding="utf-8")
            assert f"data_{formula}" in cif_text, f"CIF header missing formula {formula} in {cif_file}"

            in_text = in_file.read_text(encoding="utf-8")
            assert f"Candidate: {cid} ({formula})" in in_text, f"Candidate header missing in {in_file}"
            assert f"prefix = '{formula.lower()}'" in in_text, f"Prefix mismatch in {in_file}"
            assert f"nat = {expected_nat}" in in_text, f"nat != {expected_nat} in {in_file}"
            assert f"ntyp = {expected_ntyp}" in in_text, f"ntyp != {expected_ntyp} in {in_file}"
            assert cand["space_group_symbol"] in in_text, f"Space group {cand['space_group_symbol']} missing in {in_file}"
            assert "CELL_PARAMETERS (angstrom)" in in_text, f"Missing CELL_PARAMETERS in {in_file}"
            assert "ATOMIC_POSITIONS (crystal)" in in_text, f"Missing ATOMIC_POSITIONS in {in_file}"

            # Parse cell matrix and check non-singular determinant
            cell_rows = []
            atom_positions = []
            lines = in_text.splitlines()
            i = 0
            while i < len(lines):
                line = lines[i].strip()
                if line.startswith("CELL_PARAMETERS (angstrom)"):
                    i += 1
                    for _ in range(3):
                        cell_rows.append([float(x) for x in lines[i].strip().split()])
                        i += 1
                    continue
                elif line.startswith("ATOMIC_POSITIONS (crystal)"):
                    i += 1
                    while i < len(lines) and lines[i].strip() and not lines[i].strip().startswith(("K_POINTS", "&")):
                        parts = lines[i].strip().split()
                        if len(parts) >= 4:
                            atom_positions.append(parts)
                        i += 1
                    continue
                i += 1

            assert len(cell_rows) == 3, f"{in_file}: CELL_PARAMETERS did not parse 3 rows"
            import numpy as np

            det_cell = float(np.linalg.det(cell_rows))
            assert abs(det_cell) > 50.0, f"{in_file}: CELL_PARAMETERS det {det_cell} <= 50.0"
            assert len(atom_positions) == expected_nat, f"{in_file}: atom positions {len(atom_positions)} != nat {expected_nat}"

            # Check atomic species
            in_species = False
            species_found = []
            for line in lines:
                if "ATOMIC_SPECIES" in line:
                    in_species = True
                    continue
                if in_species:
                    if line.startswith("CELL_PARAMETERS") or line.strip() == "":
                        in_species = False
                    else:
                        parts = line.split()
                        if len(parts) >= 2:
                            elem = parts[0]
                            mass = float(parts[1])
                            species_found.append((elem, mass))
                            assert abs(mass - 1.0) > 1e-2, (
                                f"Dummy mass 1.000 found for {elem} in {in_file}: mass={mass}"
                            )
                            assert mass > 14.0, f"Unphysical mass for {elem} in {in_file}: {mass}"

            assert len(species_found) == expected_ntyp, (
                f"Expected {expected_ntyp} species in {in_file}, found {len(species_found)}"
            )

        self.log("   [OK] All shortlisted compounds possess valid, synchronized CIF & Quantum ESPRESSO decks with IUPAC atomic masses.")

    # =========================================================================
    # Documentation Consistency Checks
    # =========================================================================

    def audit_readme_markdown(self) -> None:
        """The README results block must equal a fresh render of the pipeline summary."""
        from .report_blocks import readme_block, render_results_block

        text = self.readme_path.read_text(encoding="utf-8")
        for tag in ("MP_DFT", "LITERATURE", "COMPUTED_HERE", "HEURISTIC", "ASSUMED"):
            assert tag in text, f"README.md does not explain provenance tag {tag}"
        assert readme_block(text) == render_results_block(self.live_summary_data), (
            "README results are stale: run python -m failsmart_matengine.report_blocks --write"
        )
        self.log("   [OK] README results block matches the pipeline summary.")

    def audit_superseded_documents(self) -> None:
        """Documents that keep numbers from old runs must say so at the top."""
        for name in ("HISTORICAL_RESULTS.md", "MEMORY_AND_FAILURE_LEDGER.md", "VERIFICATION_AND_TEST_REPORT.md", "PLAN.md"):
            head = "\n".join((self.root / "docs" / name).read_text(encoding="utf-8").splitlines()[:12])
            assert "HISTORICAL_RESULTS" in name or "Superseded numbers" in head, f"docs/{name} has no notice"
        self.log("   [OK] documents with superseded numbers carry a notice.")

    def audit_markdown_katex_safety(self) -> None:
        """Scan all repository Markdown files for undefined KaTeX macros and unescaped currency dollars."""
        self.log("-> Auditing Markdown KaTeX & currency-dollar safety across repository .md files ...")
        md_files = [self.readme_path] + sorted((self.root / "docs").glob("*.md"))
        banned_macros = [r"\cent", r"\celsius", r"\degree", r"\angstrom"]

        for md_path in md_files:
            assert md_path.exists(), f"Missing markdown file: {md_path}"
            lines = md_path.read_text(encoding="utf-8").splitlines()
            in_fence = False
            for idx, raw_line in enumerate(lines, start=1):
                stripped = raw_line.strip()
                if stripped.startswith("```") or stripped.startswith("~~~"):
                    in_fence = not in_fence
                    continue
                if in_fence:
                    continue

                # Strip inline code spans `...` before inspecting math/dollars
                no_code = re.sub(r"`[^`]*`", "", raw_line)

                for macro in banned_macros:
                    assert macro not in no_code, (
                        f"Banned/undefined KaTeX macro '{macro}' found in {md_path.name}:{idx}: {raw_line}"
                    )

                # Remove escaped dollars \$ and display math $$ markers
                cleaned = no_code.replace(r"\$", "")
                cleaned_single = cleaned.replace("$$", "")
                single_dollar_count = cleaned_single.count("$")
                assert single_dollar_count % 2 == 0, (
                    f"Odd number ({single_dollar_count}) of unescaped '$' on {md_path.name}:{idx} "
                    f"(likely unescaped currency '$'): {raw_line}"
                )

                # Inspect inside inline $...$ spans
                inline_spans = re.findall(r"\$([^$]+)\$", cleaned_single)
                for span in inline_spans:
                    assert "**" not in span, (
                        f"Markdown bold '**' leaked inside inline math '$...$' on {md_path.name}:{idx}: ${span}$"
                    )
                    assert "¢" not in span, (
                        f"Unicode cent '¢' inside inline math '$...$' on {md_path.name}:{idx} (keep ¢/kWh in plain text): ${span}$"
                    )

        self.log(f"   [OK] All {len(md_files)} Markdown files passed KaTeX macro & currency-dollar safety checks (0 errors).")

    # =========================================================================
    # Full Master Audit Runner
    # =========================================================================

    def run_full_audit(self) -> bool:
        """Run all verification audits and return True if 100% aligned."""
        self.log("=" * 78)
        self.log("FailSmart-MatEngine Repository Consistency & Documentation Audit")
        self.log(f"Repository Root: {self.root}")
        self.log("=" * 78)

        try:
            # v2.0 Checks
            self.load_summary_json()
            self.load_sqlite_db()
            self.audit_qe_decks()

            # v3.0 - v8.0 Checks
            self.load_live_mp_summary_json()
            self.audit_negative_synthesis_priors()
            self.audit_mp_live_qe_decks()

            # Documentation & KaTeX Safety Checks
            self.audit_readme_markdown()
            self.audit_superseded_documents()
            self.audit_markdown_katex_safety()

        except AssertionError as e:
            self.log(f"\n[FAIL] VERIFICATION AUDIT FAILED: {e}")
            return False
        except Exception as e:
            self.log(f"\n[ERROR] UNEXPECTED EXCEPTION DURING AUDIT: {e}")
            import traceback

            traceback.print_exc()
            return False

        self.log("=" * 78)
        self.log("[PASS] Files are consistent with each other (this does not validate the physics).")
        self.log("=" * 78)
        return True


def main() -> int:
    auditor = RepoConsistencyAuditor()
    success = auditor.run_full_audit()
    return 0 if success else 1


if __name__ == "__main__":
    sys.exit(main())
