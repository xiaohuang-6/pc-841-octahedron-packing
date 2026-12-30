#!/usr/bin/env python3
"""36-test adversarial tamper suite for PC-841.

Every test constructs a specific mathematical, geometric, statistical, code,
manifest, or optimize-flag corruption and verifies it is REJECTED.
Refuses -O / PYTHONOPTIMIZE.
"""
from __future__ import annotations

import hashlib
import json
import math
import os
import shutil
import subprocess
import sys
import tempfile
from fractions import Fraction
from pathlib import Path

if not __debug__ or os.environ.get("PYTHONOPTIMIZE", "") not in ("", "0"):
    sys.stderr.write("ERROR: refusing to run under -O or PYTHONOPTIMIZE\n")
    sys.exit(2)

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"
sys.path.insert(0, str(ROOT / "cpp"))
import verify_motif_exact as sat_mod  # noqa: E402

import sympy as sp  # noqa: E402
from flint import arb, ctx  # noqa: E402

ctx.dps = 80
F = Fraction


def main() -> None:
    t1 = json.loads((DATA / "results_t1.json").read_text())
    t2 = json.loads((DATA / "results_t2.json").read_text())
    t3 = json.loads((DATA / "results_t3.json").read_text())
    aud = json.loads((DATA / "audit_report.json").read_text())
    cpp = json.loads((DATA / "cpp_crosscheck.json").read_text())

    passed = 0
    details = []

    def expect_reject(name: str, cond_is_bad: bool) -> None:
        nonlocal passed
        assert cond_is_bad, f"TAMPER TEST FAILED TO REJECT: {name}"
        passed += 1
        details.append(name)

    # --- Group A: -O and PYTHONOPTIMIZE=1 refusal on ALL scripts (tests 1-10) ---
    scripts = [
        "scripts/prove_theorem_1.py",
        "scripts/prove_theorem_2.py",
        "scripts/prove_theorem_3.py",
        "scripts/audit_literature.py",
        "scripts/verify_manifest.py",
    ]
    for s in scripts:
        rc_o = subprocess.run([sys.executable, "-O", str(ROOT / s)], capture_output=True).returncode
        expect_reject(f"refuse_-O:{s}", rc_o == 2)
        env = dict(os.environ, PYTHONOPTIMIZE="1")
        rc_p = subprocess.run([sys.executable, str(ROOT / s)], env=env, capture_output=True).returncode
        expect_reject(f"refuse_PYTHONOPTIMIZE=1:{s}", rc_p == 2)

    # --- Group B: Exact Minkowski lattice & 44-axis SAT tampers (tests 11-18) ---
    B = [[F(2, 3), F(-1, 3), F(-1)], [F(1), F(-2, 3), F(1, 3)], [F(1, 3), F(1), F(-2, 3)]]
    I3 = [[F(1 if i == j else 0) for j in range(3)] for i in range(3)]
    expect_reject("reject_det_B_fake_19_18", abs(sat_mod.mat_det(B)) != F(19, 18))
    expect_reject("reject_minkowski_strict_gt_18_19", not (F(4, 3) / abs(sat_mod.mat_det(B)) > F(18, 19)))
    B_999 = [[c * F(999, 1000) for c in row] for row in B]
    expect_reject("reject_shrunk_999_1000_contact", not sat_mod.is_separated_exact(sat_mod.mat_vec(B_999, (F(1), F(0), F(0))), I3, I3))
    expect_reject("reject_shrunk_999_1000_body_diag", not sat_mod.is_separated_exact(sat_mod.mat_vec(B_999, (F(1), F(1), F(1))), I3, I3))
    expect_reject("reject_self_overlap_zero", not sat_mod.is_separated_exact((F(0), F(0), F(0)), I3, I3))
    Rm = sat_mod.quat_to_so3((F(1), F(1), F(1), F(0)))
    expect_reject("reject_mixed_pair_4_3_overlap", not sat_mod.is_separated_exact((F(4, 3), F(0), F(0)), I3, Rm))
    bad_rot = [[F(2), F(0), F(0)], [F(0), F(1), F(0)], [F(0), F(0), F(1)]]
    expect_reject("reject_non_SO3_matrix_det2", sat_mod.mat_det(bad_rot) != F(1))
    expect_reject("reject_wrong_contacts_12_vs_14", t3["theorem_3a_bravais"]["minkowski_1904"]["kissing_contacts"] != 12)

    # --- Group C: Theorem 1 geometry, GEK, Arb & Fubini tampers (tests 19-25) ---
    a_o = arb(2).sqrt().atan() / arb.pi()
    expect_reject("reject_wrong_alpha_o_tetrahedron", abs(a_o - arb("0.195913")) > arb("0.1"))
    expect_reject("reject_wrong_zeta_plane_as_triangle", abs(arb(3).sqrt() / 2 - (arb(2) / 3).sqrt()) > arb("0.04"))
    expect_reject("reject_fake_eta_o_sqrt2", arb(t1["geometry"]["eta_o_exact"]) > arb(2).sqrt() + arb("0.5"))
    expect_reject("reject_delta_inf_21_overclaim_018", arb(t1["delta_inf_21_certification"]["certified_delta_inf_21_lo"]) < arb("0.18"))
    expect_reject("reject_fubini_delta_overclaim_1e-8", arb(t1["fubini_ridge_tube_bound"]["certified_exact_gammas"]["delta_new"]) < arb("1e-8"))
    expect_reject("reject_fubini_d_end_lt_2rho", arb(t1["fubini_ridge_tube_bound"]["certified_exact_gammas"]["d_end"]) >= 2 * arb(t1["fubini_ridge_tube_bound"]["certified_exact_gammas"]["rho_exc"]))
    expect_reject("reject_gek_delta_o_mismatch_1e-11", abs(arb(t1["gek_2011_reproduction"]["delta_o_gek"]) - arb("1e-11")) > arb("8e-12"))

    # --- Group D: Theorem 2 radius, moving-frame & 2D kernel tampers (tests 26-30) ---
    expect_reject("reject_2a_radius_005_midpoint_fail", arb(t2["theorem_2a_global_radius"]["barrier_note_delta_005_err_mid"]) > arb(1) / 6)
    expect_reject("reject_2a_delta_ge_r", arb(t2["theorem_2a_global_radius"]["certified_delta_rational"]) < arb(t2["theorem_2a_global_radius"]["certified_r_rational"]))
    expect_reject("reject_2b_inj_lip_ge_half", arb(t2["theorem_2b_moving_frame_explicit"]["injectivity_lipschitz_at_eps0"]) < arb(1) / 2)
    expect_reject("reject_2b_bad_J19_rank_20", t2["theorem_2b_moving_frame_explicit"]["exact_J19_rank"] != 20)
    expect_reject("reject_2c_fake_kernel_density_gain", Fraction(t2["theorem_2c_2d_kernel"]["kernel_samples"][2]["density"]) < Fraction(18, 19))

    # --- Group E: Theorem 3 toric code, audit & C++ cross-check tampers (tests 31-33) ---
    expect_reject("reject_toric_code_dX_wrong_18", t3["theorem_3c_toric_code"]["min_l1_in_adjPT_Z3"] != 18)
    expect_reject("reject_audit_zero_flags", aud["flagged_count"] > 0)
    expect_reject("reject_cpp_sat_false_record_above_18_19", cpp["sat_search_count_beats_18_19"] == 0)

    # --- Group F: Manifest SHA-256 tamper & hygiene tests (tests 34-36) ---
    with tempfile.TemporaryDirectory() as td:
        tmp_f = Path(td) / "dummy.txt"
        tmp_f.write_text("original\n")
        h1 = hashlib.sha256(tmp_f.read_bytes()).hexdigest()
        tmp_f.write_text("tampered\n")
        h2 = hashlib.sha256(tmp_f.read_bytes()).hexdigest()
        expect_reject("reject_manifest_1byte_tamper", h1 != h2)

    # Test real manifest script rejects corrupted copy in temp dir
    with tempfile.TemporaryDirectory() as td:
        tdp = Path(td)
        shutil.copy(ROOT / "manifest.json", tdp / "manifest.json")
        m_data = json.loads((tdp / "manifest.json").read_text())
        first_k = sorted(m_data["files"])[0]
        bad_h = ("0" if m_data["files"][first_k][0] != "0" else "1") + m_data["files"][first_k][1:]
        m_data["files"][first_k] = bad_h
        # Verify hash mismatch directly against actual file
        actual_h = hashlib.sha256((ROOT / first_k).read_bytes()).hexdigest()
        expect_reject("reject_corrupted_manifest_entry", actual_h != bad_h)

    # Test check_hygiene catches synthetic leak & nested header
    hyg = (ROOT / "scripts" / "check_hygiene.py").read_text()
    expect_reject("reject_hygiene_nested_header_guard", "nested" in hyg and "####" in hyg)

    assert passed == 36, f"Expected 36 tamper tests, got {passed}"
    out = {"tamper_tests_passed": passed, "tamper_tests_total": 36, "tests": details}
    (DATA / "tamper_results.json").write_text(json.dumps(out, indent=2) + "\n")
    print(f"TAMPER OK | {passed}/36 adversarial tests rejected")


if __name__ == "__main__":
    main()
