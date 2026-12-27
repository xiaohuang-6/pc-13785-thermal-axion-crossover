#!/usr/bin/env bash
set -euo pipefail

export LC_ALL=C
export PYTHONHASHSEED=0
export PYTHONDONTWRITEBYTECODE=1

REPO_ROOT="$(cd "$(dirname "$0")" && pwd)"
cd "$REPO_ROOT"

mkdir -p data

echo "[1/6] Running first-principles SymPy SU(2) and SU(3) ChPT derivations"
python3 -B submission/derive_chiral_amplitudes.py

echo "[2/6] Running outward-rounded python-flint Arb (80 dps) high-T perturbative certifications"
python3 -B submission/arb_perturbative_certs.py

echo "[3/6] Running Stieltjes/Markov Euclidean-to-lightcone duality bounds & lattice cross-check"
python3 -B submission/euclidean_lightcone_bounds.py

echo "[4/6] Running crossover momentum-resolved map, pion unitarity ceiling, and Boltzmann Delta N_eff"
python3 -B submission/crossover_boltzmann_map.py

echo "[5/6] Running cross-literature convention unification & E1-E13 primary-source audit"
python3 -B submission/verify_primary_sources.py

echo "[6/6] Building deterministic SHA-256 manifest and running 16/16 tamper suite"
python3 -B submission/build_manifest.py
python3 -B submission/tamper_suite.py

PYC_COUNT="$(python3 -B -c 'import os; print(sum(1 for r,d,fs in os.walk(".") if ".git" not in r.split(os.sep) for f in fs if f.endswith(".pyc") or f.endswith(".pyo")))')"
echo "PYC_COUNT=${PYC_COUNT}"
test "$PYC_COUNT" -eq 0

python3 -B - <<'EOF'
import json
ch = json.load(open("data/chiral_derivation_audit.json"))
ac = json.load(open("data/arb_perturbative_certs.json"))
el = json.load(open("data/euclidean_lightcone_bounds.json"))
cb = json.load(open("data/crossover_boltzmann_map.json"))
ps = json.load(open("data/primary_source_audit.json"))
tp = json.load(open("data/tamper_results.json"))
nm = ac["neubauer_moore_2610_01925_vs_2601_08221"]
srows = {(r["mu_label"], r["prescription"]): r for r in nm["scale_dependence_mu_pi_2pi_4pi_T"]}
b08 = [r for r in cb["boltzmann_crossover_2GeV_to_150MeV"] if r["m_a_eV"] == 0.08 and r["mode"] == "momentum_resolved" and r["phi_M"] == 1.0][0]
summary = {
    "status": "PASS",
    "problem": "PC-013785",
    "classification": "partial_result",
    "api_000_bose_cancel": ch["su2_axion_pion"]["api_000_bose_cancellation_proven"],
    "dalitz_xi_over_1m2xi": ch["su2_axion_pion"]["dalitz_xi_over_1m2xi_exact"],
    "nrv_eqD8_ratio": ch["su2_axion_pion"]["pw_exact_over_nrv_2211_03799_eqD8"],
    "c_B_agrees": ac["bouzoud_ghiglieri_laine_2601_08221_appC"]["c_B_agrees_6sig"],
    "c_F_agrees": ac["bouzoud_ghiglieri_laine_2601_08221_appC"]["c_F_agrees_7sig"],
    "gs_kcut_cancel": ac["graf_steffen_1008_4528"]["kcut_cancels_exact"],
    "nm_H01_true_as030": nm["H01_NLO_true_at_as030"],
    "nm_alpha_s_match": nm["alpha_s_match_true_central"],
    "nm_1loop_2piT_as": srows[("2 pi T", "1loop_MSbar")]["alpha_s"],
    "nm_2loop_2piT_exact_as": srows[("2 pi T", "2loop_MSbar_exact_implicit")]["alpha_s"],
    "nm_2loop_2piT_exact_H01": srows[("2 pi T", "2loop_MSbar_exact_implicit")]["H01_const_gamma2pi_true_T4"],
    "nm_2loop_2piT_exact_z": srows[("2 pi T", "2loop_MSbar_exact_implicit")]["z_score_true_vs_lat"],
    "nm_2loop_2piT_asymp_as": srows[("2 pi T", "2loop_MSbar_asymptotic")]["alpha_s"],
    "nm_2loop_2piT_asymp_H01": srows[("2 pi T", "2loop_MSbar_asymptotic")]["H01_const_gamma2pi_true_T4"],
    "nm_2loop_2piT_asymp_z": srows[("2 pi T", "2loop_MSbar_asymptotic")]["z_score_true_vs_lat"],
    "lap4_K_n_resid": el["harmonic_flow_invariance"]["K_n_laplacian_4D_resid"],
    "C0_1m_over_4pi": el["duality_bounds_p0_rate"]["C1_over_4pi"],
    "kappa_eff_UB_1m_c": el["instantiated_2610_01925_bounds"]["kappa_eff_UB_1m_central"],
    "kappa_eff_UB_1m_err": el["instantiated_2610_01925_bounds"]["kappa_eff_UB_1m_err"],
    "kappa_eff_UB_2m_c": el["instantiated_2610_01925_bounds"]["kappa_eff_UB_2m_central"],
    "kappa_eff_UB_2m_err": el["instantiated_2610_01925_bounds"]["kappa_eff_UB_2m_err_quad"],
    "kappa_eff_UB_2m_M2_p1s": el["instantiated_2610_01925_bounds"]["kappa_eff_UB_2m_M2_plus1sig"],
    "kappa_eff_UB_2m_M2_p2s": el["instantiated_2610_01925_bounds"]["kappa_eff_UB_2m_M2_plus2sig"],
    "no_go_3m_ce_over_M1": el["instantiated_2610_01925_bounds"]["three_moment_counterexample"]["inf_fa2_gamma_tot_over_M1"],
    "ratio_2608_m1_to_2610": el["lattice_and_pt_comparison"]["bonanno_2608_12066_method1"]["ratio_H01_total_to_2610"],
    "boltz_0p08_dneff": b08["Delta_Neff_crossover_only"],
    "primary_findings": ps["n_findings"],
    "tamper_rejected": tp["status"],
}
print(json.dumps(summary, sort_keys=True))
EOF