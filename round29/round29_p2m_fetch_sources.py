#!/usr/bin/env python3
"""Check retrievability of accepted Lean sources for selected Round 29 candidate theorems."""
import json, os, sys, time
import round29_p2m_query as q

KEYS = [
 "mzv_stuffle","mzv_euler_two_one","zagier_conjecture","hoffman_basis_rat",
 "algebraicIndependent_pi_oddZeta","period_cohomology_hecke","period_cohomology_exists",
 "eichlerPeriodPolynomial_limit_at_cusp",
 "maass_raise_lower","modular_group_volume","maass_selberg_two_pairs",
 "eichler_selberg_weight_two","eichler_selberg_weight_ge_three","spectral_side_truncated_gl2",
 "transfer_operator_p",
 "global_artin_hilbertClassField","hilbertClassField_unique","le_hilbertClassField_iff",
 "range_ideleClassNorm_hilbertClassField","adjoin_j_eq_hilbertClassField",
 "dirichlet_class_number_formula","gaussian_residue_pi_div_four","formClasses_equiv_idealClasses",
 "existsUnique_reduced_and_finite","card_automorphs","kronecker_hurwitz_class_number_relation",
 "sum_conjClasses_hurwitzClassNumber",
 "e8_has_240_roots","kissing_number_twentyfour_lower","sphere_packing_gegenbauer_branch_sum",
 "sphere_sos_gegenbauer_deriv_one",
 "tau_prime_bound","tau_multiplicative","tau_q_expansion","L_euler_product","ramanujan_petersson",
 "petersson_weight_one","deligne_hecke_root_bound","deligne_hecke_root_bound_weight_two",
 "tau_odd_iff_odd_square","thetaN_functional_equation","tunnell_card_aRep","tunnell_card_bRep",
 "tunnell_n41_card_ARep","langlands_tunnell_weightOneLift_smooth",
 "langlands_tunnell_weightOneLift_cuspidal",
 "perron_error_le","perronIntegral_norm_le","perronKernel_error_le","partialSum_isBigO",
 "grh_perron_cancellation","grh_half_integer_perron","smoothed_explicit_formula","wiener_ikehara",
 "finite_fields_zeta_functional_eq","LPolynomial_eval_one_class_number",
 "pic0_frobenius_fixed_class_numbers","charpoly_frobenius_Pic0_eq_Lpoly",
 "tateModule_Pic0_free_rank_two_mul_genus","dwork_rationality_explicit","weil_polynomials_unique",
 "mobius_inversion","zetaFunction_transport_localFieldIso",
]

if __name__ == "__main__":
    cand = json.load(open("round29_candidates.json"))
    out = json.load(open("round29_sources.json")) if os.path.exists("round29_sources.json") else {}
    start = int(sys.argv[1]) if len(sys.argv) > 1 else 0
    end = int(sys.argv[2]) if len(sys.argv) > 2 else len(KEYS)
    for key in KEYS[start:end]:
        if key in out and out[key].get("done"):
            continue
        th = cand[key]["theorem"]
        tid = th["theorem_id"]
        rec = {"theorem_id": tid, "theorem_name": th["theorem_name"], "status": th["status"]}
        subs = q.api(f"/theorems/{tid}/submissions", {"status": "ACCEPTED,SKETCH_ACCEPTED", "limit": 10})
        rec["submissions_http_error"] = subs.get("_error")
        slist = subs.get("submissions", [])
        rec["n_submissions"] = len(slist)
        rec["total_submissions"] = subs.get("total")
        rec["submission_ids"] = [s.get("id") for s in slist[:3]]
        rec["submission_statuses"] = [s.get("status") for s in slist[:3]]
        rec["submission_explanations_len"] = [len(s.get("explanation") or "") for s in slist[:3]]
        sols = []
        for s in slist[:2]:
            sid = s.get("id")
            if not sid:
                continue
            sol = q.api(f"/submissions/{sid}/solution")
            content = sol.get("content")
            sols.append({
                "submission_id": sid,
                "error": sol.get("_error"),
                "has_content": bool(content),
                "len": len(content) if content else 0,
                "head": (content or "")[:300],
            })
        rec["solutions"] = sols
        rec["done"] = True
        out[key] = rec
        json.dump(out, open("round29_sources.json", "w"), indent=1)
        print(key, th["status"], rec["n_submissions"], [s.get("len") for s in sols], rec.get("submissions_http_error"), flush=True)
