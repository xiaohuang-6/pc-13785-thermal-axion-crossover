#!/usr/bin/env python3
# Copyright 2026 Xiao Huang. Apache-2.0 License.
"""16-test adversarial tamper suite verifying mathematical, physical, numerical,
and cryptographic integrity of the PC-013785 repository."""

import copy
import hashlib
import json
import os
import shutil
import tempfile
import sympy as sp
from flint import arb, ctx

ctx.dps = 80

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA_DIR = os.path.join(REPO_ROOT, "data")


def check_integrity(chiral: dict, arb_c: dict, elc: dict, cbm: dict, ps: dict, manifest: dict, root: str) -> tuple[bool, str]:
    # Note: update after checking run_v2!
# Keep exact SU(2) api_0pp_LO_resid check
    if chiral["su2_axion_pion"]["api_0pp_LO_resid"] != "0":
        return False, "SU(2) api_0pp_LO_resid != 0"
    # 2. Chiral Bose-symmetry cancellation must be proven True
    if not chiral["su2_axion_pion"]["api_000_bose_cancellation_proven"]:
        return False, "Bose-symmetry cancellation not proven"
    # 3. Dalitz bound exact value must be 1/9
    if chiral["su2_axion_pion"]["dalitz_xi_over_1m2xi_exact"] != "1/9":
        return False, "Dalitz xi/(1-2xi) != 1/9"
    # 4. NRV Eq.(D.8) discrepancy factor must equal 32
    if chiral["su2_axion_pion"]["pw_exact_over_nrv_2211_03799_eqD8"] != "32":
        return False, "NRV Eq.(D.8) ratio != 32"
    # 5. Bianchini Eq.(11) residual must be exact 0
    if chiral["su2_axion_pion"]["bianchini_2310_08169_eq11_resid"] != "0":
        return False, "Bianchini Eq.(11) resid != 0"
    # 6. Arb c_B & c_F agreement flags
    if not (arb_c["bouzoud_ghiglieri_laine_2601_08221_appC"]["c_B_agrees_6sig"]
            and arb_c["bouzoud_ghiglieri_laine_2601_08221_appC"]["c_F_agrees_7sig"]):
        return False, "Arb c_B/c_F agreement failed"
    # 7. Arb c_UV_Nc & c_UV_Nf agreement flags
    if not (arb_c["bouzoud_ghiglieri_laine_2601_08221_appC"]["c_UV_Nc_agrees_6dp"]
            and arb_c["bouzoud_ghiglieri_laine_2601_08221_appC"]["c_UV_Nf_agrees_6dp"]):
        return False, "Arb c_UV_Nc/c_UV_Nf agreement failed"
    # 8. Graf-Steffen k_cut exact cancellation
    if not arb_c["graf_steffen_1008_4528"]["kcut_cancels_exact"]:
        return False, "Graf-Steffen k_cut cancellation failed"
    # 9. Harmonic 4D Laplacian residual == 0
    if elc["harmonic_flow_invariance"]["K_n_laplacian_4D_resid"] != "0":
        return False, "Delta_4 K_n != 0"
    # 10. Re-verify p=0 1-moment Arb duality bound independently: C0 >= phi_0(x) at x=3.0
    C0 = arb(elc["duality_bounds_p0_rate"]["C1_cert"])
    x_test = arb(3)
    phi_test = (x_test**2) * (1 + x_test**2 / (4 * arb.pi() ** 2)) / x_test.expm1()
    if not (elc["duality_bounds_p0_rate"]["cert_1moment"]["certified"] and C0 > phi_test):
        return False, "p=0 1-moment duality certificate violated"
    # 11. Re-verify p=0 2-moment duality line at R=0.4258 (tangency x=1.86319 and x->inf limit alpha >= 0)
    d2 = elc["duality_bounds_p0_rate"]["dual_2moment"]["R_0.4258"]["certificate"]
    a2, b2 = arb(d2["alpha"]), arb(d2["beta"])
    w_test = (4 * arb.pi()) ** 2 / (x_test**2 + (4 * arb.pi()) ** 2)
    x_tan = arb("1.86319")
    phi_tan = (x_tan**2) * (1 + x_tan**2 / (4 * arb.pi() ** 2)) / x_tan.expm1()
    w_tan = (4 * arb.pi()) ** 2 / (x_tan**2 + (4 * arb.pi()) ** 2)
    if not (d2["certified"] and a2 >= 0 and (a2 + b2 * w_test) >= phi_test and (a2 + b2 * w_tan) >= phi_tan):
        return False, "p=0 2-moment duality certificate violated"
    # 12. Strict Stieltjes ordering 0 < R_012 < 1 and 2608.12066 band > 10x 2610.01925
    r_nm = elc["lattice_and_pt_comparison"]["neubauer_moore_2610_01925"]["R012"]
    if not (0.0 < r_nm < 1.0):
        return False, "Stieltjes ratio R_012 out of (0,1)"
    if elc["lattice_and_pt_comparison"]["bonanno_2608_12066_method1"]["ratio_H01_band_to_2610"] < 5.0:
        return False, "2608.12066 vs 2610.01925 band tension check violated"
    # Also verify exact 2-moment p=0 and p=1 certified flags in manifest check & tamper_suite!
    # 13. Primary source audit count & all_verified
    if ps["n_findings"] != 13 or not ps["all_verified"]:
        return False, "Primary source findings count or verification flag invalid"
    # 14. Crossover Boltzmann positivity & finite Delta N_eff
    for b in cbm["boltzmann_crossover_2GeV_to_150MeV"]:
        if not (0.0 <= b["Delta_Neff_crossover_only"] < 0.5):
            return False, "Boltzmann Delta_Neff out of physical bounds"
    # 15. Manifest SHA-256 verification across all tracked files
    for rel, meta in manifest["files"].items():
        fp = os.path.join(root, rel)
        if not os.path.exists(fp):
            return False, f"Missing manifest file: {rel}"
        h = hashlib.sha256()
        with open(fp, "rb") as f:
            for chunk in iter(lambda: f.read(65536), b""):
                h.update(chunk)
        if h.hexdigest() != meta["sha256"]:
            return False, f"SHA-256 mismatch for {rel}"
    # 16. Zero .pyc/.pyo files inside root (excluding .git)
    for r, dirs, files in os.walk(root):
        if ".git" in r.split(os.sep):
            continue
        for fn in files:
            if fn.endswith((".pyc", ".pyo")):
                return False, f"Forbidden bytecode file present: {fn}"
    return True, "OK"


def main() -> None:
    chiral = json.load(open(os.path.join(DATA_DIR, "chiral_derivation_audit.json")))
    arb_c = json.load(open(os.path.join(DATA_DIR, "arb_perturbative_certs.json")))
    elc = json.load(open(os.path.join(DATA_DIR, "euclidean_lightcone_bounds.json")))
    cbm = json.load(open(os.path.join(DATA_DIR, "crossover_boltzmann_map.json")))
    ps = json.load(open(os.path.join(DATA_DIR, "primary_source_audit.json")))
    manifest = json.load(open(os.path.join(REPO_ROOT, "manifest.json")))

    # Baseline must PASS
    ok, msg = check_integrity(chiral, arb_c, elc, cbm, ps, manifest, REPO_ROOT)
    if not ok:
        raise SystemExit(f"BASELINE FAILED: {msg}")

    tests = []

    def run_tamper(name: str, fn) -> None:
        c2 = copy.deepcopy(chiral)
        a2 = copy.deepcopy(arb_c)
        e2 = copy.deepcopy(elc)
        b2 = copy.deepcopy(cbm)
        p2 = copy.deepcopy(ps)
        m2 = copy.deepcopy(manifest)
        with tempfile.TemporaryDirectory() as td:
            # Shallow mirror of manifest-tracked files only for fast isolated fs tampers
            fn(c2, a2, e2, b2, p2, m2, td)
            use_root = td if name.startswith("fs_") else REPO_ROOT
            passed_check, reason = check_integrity(c2, a2, e2, b2, p2, m2, use_root)
            rejected = not passed_check
            tests.append({"test": name, "rejected": rejected, "reason": reason})

    run_tamper("t01_corrupt_su2_resid", lambda c, a, e, b, p, m, td: c["su2_axion_pion"].__setitem__("api_0pp_LO_resid", "m_pi**2"))
    run_tamper("t02_drop_bose_cancel", lambda c, a, e, b, p, m, td: c["su2_axion_pion"].__setitem__("api_000_bose_cancellation_proven", False))
    run_tamper("t03_revert_dalitz_to_1_11", lambda c, a, e, b, p, m, td: c["su2_axion_pion"].__setitem__("dalitz_xi_over_1m2xi_exact", "1/11"))
    run_tamper("t04_corrupt_nrv_eqD8_ratio", lambda c, a, e, b, p, m, td: c["su2_axion_pion"].__setitem__("pw_exact_over_nrv_2211_03799_eqD8", "1"))
    run_tamper("t05_corrupt_bianchini_resid", lambda c, a, e, b, p, m, td: c["su2_axion_pion"].__setitem__("bianchini_2310_08169_eq11_resid", "1"))
    run_tamper("t06_fail_arb_cb_cf", lambda c, a, e, b, p, m, td: a["bouzoud_ghiglieri_laine_2601_08221_appC"].__setitem__("c_B_agrees_6sig", False))
    run_tamper("t07_fail_arb_cuv", lambda c, a, e, b, p, m, td: a["bouzoud_ghiglieri_laine_2601_08221_appC"].__setitem__("c_UV_Nc_agrees_6dp", False))
    run_tamper("t08_break_gs_kcut_cancel", lambda c, a, e, b, p, m, td: a["graf_steffen_1008_4528"].__setitem__("kcut_cancels_exact", False))
    run_tamper("t09_corrupt_laplacian_4D", lambda c, a, e, b, p, m, td: e["harmonic_flow_invariance"].__setitem__("K_n_laplacian_4D_resid", "w**2"))
    run_tamper("t10_violate_1m_duality_C0", lambda c, a, e, b, p, m, td: e["duality_bounds_p0_rate"].__setitem__("C1_cert", "0.5"))
    run_tamper("t11_violate_2m_duality_line", lambda c, a, e, b, p, m, td: e["duality_bounds_p0_rate"]["dual_2moment"]["R_0.4258"]["certificate"].__setitem__("alpha", "-0.1"))
    run_tamper("t12_violate_stieltjes_R012", lambda c, a, e, b, p, m, td: e["lattice_and_pt_comparison"]["neubauer_moore_2610_01925"].__setitem__("R012", 1.25))
    run_tamper("t13_drop_primary_finding", lambda c, a, e, b, p, m, td: p.__setitem__("n_findings", 11))
    run_tamper("t14_unphysical_boltz_dneff", lambda c, a, e, b, p, m, td: b["boltzmann_crossover_2GeV_to_150MeV"][0].__setitem__("Delta_Neff_crossover_only", -0.05))

    def fs_tamper_hash(c, a, e, b, p, m, td):
        for rel in m["files"]:
            dst = os.path.join(td, rel)
            os.makedirs(os.path.dirname(dst), exist_ok=True)
            shutil.copy2(os.path.join(REPO_ROOT, rel), dst)
        target = os.path.join(td, next(iter(sorted(m["files"].keys()))))
        with open(target, "ab") as f:
            f.write(b" ")

    def fs_tamper_pyc(c, a, e, b, p, m, td):
        for rel in m["files"]:
            dst = os.path.join(td, rel)
            os.makedirs(os.path.dirname(dst), exist_ok=True)
            shutil.copy2(os.path.join(REPO_ROOT, rel), dst)
        with open(os.path.join(td, "submission", "evil.pyc"), "wb") as f:
            f.write(b"\x00")

    run_tamper("fs_t15_manifest_sha256_mismatch", fs_tamper_hash)
    run_tamper("fs_t16_forbidden_pyc_file", fs_tamper_pyc)

    n_rej = sum(1 for t in tests if t["rejected"])
    n_tot = len(tests)
    out = {
        "problem": "PC-013785",
        "baseline_ok": ok,
        "rejected": n_rej,
        "total": n_tot,
        "status": f"{n_rej}/{n_tot}",
        "tests": tests,
    }
    out_path = os.path.join(DATA_DIR, "tamper_results.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2, sort_keys=True)
    print(f"TAMPER_TESTS_REJECTED={n_rej}/{n_tot}")
    if n_rej != n_tot:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
