#!/usr/bin/env python3
"""Fetch details, submission lists and solution sources for Round 29 candidate theorems."""
import json, os, sys, time
import round29_p2m_query as q

IDS = {
 # MZV / double shuffle / period polynomials
 "mzv_stuffle": "c4d4dd11-0f58-4d43-9455-3703f415c7b2",
 "mzv_euler_two_one": "95a97589-6cfd-4af3-af97-82a0a1801e68",
 "zagier_conjecture": "551fe5e4-dc41-5f74-be55-23008de99336",
 "hoffman_basis_rat": "e3ae51b2-ea9f-5e4c-a9a6-22fb4b0981e6",
 "algebraicIndependent_pi_oddZeta": "29ad50ca-56a4-5b3b-89d2-e09cef2aed61",
 "mzv_shuffle": "fbc2a00b-3a2d-408a-ad73-456ad42824cc",
 "regularized_double_shuffle_implies_pentagon": "627db07a-9945-517e-a3b6-fcbada6f6ea1",
 "broadhurst_kreimer_depth_graded_dimensions": "e5509666-d727-5929-92ea-26584387a47e",
 "totally_odd_depth_graded_mzv_dimensions": "d10a9779-6e4c-5705-bba1-190c8c498b93",
 "okounkov_filtered_qmzv_dimensions": "7946dd32-b4c9-5ddc-a957-f1f2cd2a8439",
 "kaneko_zagier_finite_symmetric_mzv_algebra": "ac123fac-9ae6-5a2d-ae8e-d78b4fce81bc",
 "zhao_finite_mzv_family_independent": "7cc700e0-bdbc-5faf-b367-a50950e81303",
 "period_cohomology_hecke": "3b89e47d-4df3-4261-9c0b-3153ce757814",
 "period_cohomology_exists": "c346aaac-d748-4f4f-bc7f-e9c57a8a5697",
 "eichlerPeriodPolynomial_limit_at_cusp": "97b80088-6664-44d3-8a82-e1365092174c",
 # Selberg / Maass / transfer operators
 "maass_raise_lower": "2d7b8504-0dda-5cda-90e9-06a9b5b85c81",
 "modular_group_volume": "4e3773de-df55-4f81-8b42-967fcb23e1f8",
 "maass_selberg_two_pairs": "a168368e-f436-5f41-a76e-9f1f840802a2",
 "eichler_selberg_weight_two": "c667909b-538f-423a-a328-7556087b006f",
 "eichler_selberg_weight_ge_three": "822ca8a9-0b3f-4e9a-b118-92f785f07d8a",
 "spectral_side_truncated_gl2": "945336cf-e29d-5b36-a59c-c65685a2cb5d",
 "transfer_operator_p": "29232eaa-5721-5da1-92c5-d382ef3c57d7",
 "ramanujan_selberg_gln": "f431f17d-03c4-5779-900d-640ca63029f8",
 "eigenvalue_one_quarter_artin": "b9c273e0-5dbc-50d2-9185-05e6b641acd8",
 "gln_laplace": "20a7187b-c414-5a54-820f-34eb09abf1c8",
 "gln_maass_eigenvalues_algebraic": "97cc0866-10c8-58b1-b0c6-cb5d3dd3b3e8",
 "gln_maass_adelic": "a2093914-1144-581d-8bb3-3fdf070b9691",
 "horocycle_equidistribution": "51a40163-00b8-4561-aecd-c6131a3254a0",
 # CFT / Hilbert class field / Artin / Hecke
 "global_artin_hilbertClassField": "5bf8851e-f3ec-5f5a-85e1-7db8079e2ea7",
 "hilbertClassField_unique": "dabe205a-1151-49bf-b946-a9add0f0115b",
 "le_hilbertClassField_iff": "d7e890a5-32e1-55b0-8ae9-87b0521d8332",
 "range_ideleClassNorm_hilbertClassField": "b0df1e6b-982d-539b-aa8f-7a3af930e45e",
 "adjoin_j_eq_hilbertClassField": "0516443d-5515-57b7-a1d6-473b303a1bbd",
 "dirichlet_class_number_formula": "815bd729-ffec-4726-a2cf-0332ee8a236e",
 "gaussian_residue_pi_div_four": "d71fd21a-3a91-4972-9909-da3dc2d3ee69",
 "formClasses_equiv_idealClasses": "475e0f86-54a9-4223-803d-761d10de21e3",
 "existsUnique_reduced_and_finite": "fb451f8d-6e7d-4548-bead-36fb1b7dc088",
 "card_automorphs": "91b6fe9c-c596-4c60-a866-47e157060723",
 "kronecker_hurwitz_class_number_relation": "b87b7e76-42b0-4359-afcb-5f81b504eea7",
 "sum_conjClasses_hurwitzClassNumber": "9e80ccf7-38b3-41ee-813b-497611418bb2",
 "langlands_tunnell_reciprocity": "05e2f575-e1f6-48f5-a992-60f7b04a832d",
 "hilbert_class_field_open": "0f01e7d1-cf23-4f63-8893-44a58f954ddd",
 "dedekind_zeta_zero_at_half": "42a9d5e8-6357-4e26-9253-cb477b627d46",
 "artin_holomorphy": "c0656ae0-807b-54fa-a465-503c67a4b134",
 "artin_reciprocity_nilpotent": "a3662f4e-4688-4200-875a-cdae06c28225",
 # E8 / Leech / designs / Ramanujan tau / half-integral weight / Tunnell
 "e8_has_240_roots": "0a85bc2f-8966-47cd-8a87-098a09aadd45",
 "kissing_number_twentyfour_lower": "e95da47c-beee-4f55-9a72-cdb6ba24929c",
 "kissing_number_twentyfour": "d7420cf6-889b-434c-95d9-1790a66c47fd",
 "leech_design_phase_diagram": "b94c23fe-97da-4324-805f-682c419b3c91",
 "odd_design_global_cutoff": "ed4f8803-77df-439a-a63b-3540b6999bfd",
 "lefebvre_gegenbauer_positive_definite": "da6d8c66-3b61-4e0b-97c4-5424e64fd02c",
 "sphere_sos_funk_hecke": "d0562921-a690-49f1-9d7f-0705c8513329",
 "sphere_sos_prop18": "6c3672d9-00f7-4c4f-9bf7-e9be770d04f3",
 "sphere_sos_thm6_first": "5ff33cb3-ab39-4462-adbe-51dcf0351700",
 "sphere_sos_thm6_second": "a0bd597e-8687-4c08-bb83-d7c01fe25248",
 "sphere_sos_lamMax_toep": "271ce7f4-c02f-4eda-b3c9-a76f11f5cbce",
 "sphere_packing_gegenbauer_branch_sum": "d10fb6b1-eb5e-4a31-bf98-9b4cd03af9aa",
 "sphere_sos_gegenbauer_deriv_one": "e88ad61b-bf64-4fcc-a279-54d07acc3da9",
 "sphere_packing_dim_4_optimal": "fd02172f-5f0a-488e-89c5-1d40736ac145",
 "sphere_packing_dim_4_to_7": "d998d4b5-5833-59ed-81c1-6a4a943ea210",
 "tau_prime_bound": "127be076-0942-4db7-b8ef-639832726fc0",
 "tau_multiplicative": "aeace769-463e-46a0-bf4e-916f8d2013ab",
 "tau_q_expansion": "3e02cdc9-a574-4e27-91b4-657972735f82",
 "L_euler_product": "05e7e8e6-265a-41a4-8961-f91493e799e4",
 "ramanujan_petersson": "3c5fc8a7-91a1-4082-8d56-e8060c83c825",
 "petersson_weight_one": "a7067957-40d5-43e8-9ad3-441651ffbb35",
 "deligne_hecke_root_bound": "9767e3b0-1c79-4597-98e0-4adb36f9bf2b",
 "deligne_hecke_root_bound_weight_two": "dd18c626-299d-46c5-8fc3-5732b6e93438",
 "tau_odd_iff_odd_square": "2d54de55-7335-4931-bf85-823281140da3",
 "congruent_tunnell_odd_converse": "c5c8ddd7-400b-48c1-a6c3-f68a88d93a63",
 "congruent_tunnell_even_converse": "b8291203-2049-47ee-b43b-21312157aa1d",
 "thetaN_functional_equation": "c3a4978c-2cfa-5cfa-beb3-9e3bb8049739",
 "tunnell_card_aRep": "9ec57ea6-d6d7-54dc-83b1-3b949050691c",
 "tunnell_card_bRep": "e7dd2e2e-baf6-467d-98b9-3abe9facc9e1",
 "tunnell_n41_card_ARep": "a57e0564-661f-4396-b841-cc2f846a7ba4",
 "langlands_tunnell_weightOneLift_smooth": "009fcee6-45b8-56f3-bb41-1d966db83847",
 "langlands_tunnell_weightOneLift_cuspidal": "eaf891b8-fd20-5aa6-bd42-1a9916636c3b",
 # Perron / explicit formula / Dirichlet series
 "perron_error_le": "d647845d-3a18-4604-88e5-9853aa672b1f",
 "perronIntegral_norm_le": "da1e2a3c-f0a1-40f7-bef9-29ca8fb29d50",
 "perronKernel_error_le": "fe2b17e9-d9cc-4380-a904-e56ee4d55d14",
 "partialSum_isBigO": "0cfc5f9d-8e47-4920-b235-f80b5f4f55a7",
 "grh_perron_cancellation": "a24f433b-98be-4912-811e-4c701330524c",
 "grh_half_integer_perron": "c66530e9-647d-425a-9660-ddbe60ac0c79",
 "smoothed_explicit_formula": "56f8eb2a-3637-44f7-a983-a0edd29eb1b5",
 "wiener_ikehara": "6b01b613-a0af-4d5f-afd5-0446501ec557",
 "granville_koukoulopoulos_thm4": "43251b23-3f12-56cf-9b74-8ee0038ff262",
 "selberg_zeros_degree25": "42341151-94df-5c4b-9028-8fc68af0b439",
 "hamburger": "123464e4-d45b-43d9-911e-4b45f9826b83",
 # Function field / Weil / Mobius
 "finite_fields_zeta_functional_eq": "05a5ba85-c0f8-4713-acda-686c9a172566",
 "LPolynomial_eval_one_class_number": "d1715ce3-9a9e-5fdc-a903-a793d6ebf6c5",
 "pic0_frobenius_fixed_class_numbers": "e014c289-ea2b-5afb-9926-c845f9c7f9f3",
 "charpoly_frobenius_Pic0_eq_Lpoly": "4a669f7f-345f-590f-b818-ca8388db8d40",
 "tateModule_Pic0_free_rank_two_mul_genus": "4d6eb22d-98ab-513a-9096-ca23ae68b0d3",
 "dwork_rationality_explicit": "b922d788-9fd3-4a26-8fa7-35f4bcab468b",
 "weil_polynomials_unique": "0fb8adc3-1cf6-4b25-ae22-b3172e66869e",
 "mobius_inversion": "32fb98e8-b0f1-4ac2-af76-418e196972c6",
 "weil_conjectures_riemann_hypothesis": "6ebaa872-1d55-4ba1-86b9-0d346f8dbaff",
 "weil_conjectures": "d190764e-e826-4a4a-b48d-f58a22ee5987",
 "hecke_grh": "73e25778-eb2d-4f91-bc7a-7938f23bcb24",
 "zetaFunction_transport_localFieldIso": "c329dd2e-25df-5aa4-8c60-10163602d7e7",
}

# Some IDs above were reconstructed from truncated display and may be wrong; verify via
# name lookup against the stored search JSONs before fetching.
def build_id_index():
    idx = {}
    for f in ["round29_search_details.json", "round29_search_open.json"]:
        if not os.path.exists(f):
            continue
        data = json.load(open(f))
        for qq, r in data.items():
            for it in r.get("theorems", []):
                idx[it["theorem_id"]] = it
                idx[it["theorem_name"]] = it
    return idx

if __name__ == "__main__":
    idx = build_id_index()
    name_of = {k: v for k, v in IDS.items()}
    resolved = {}
    for key, val in IDS.items():
        # val may be id or (accidentally) name
        if val in idx:
            resolved[key] = idx[val]["theorem_id"]
        else:
            # try matching by suffix of name
            hits = [it for nm, it in idx.items() if nm == val]
            resolved[key] = val  # keep; fetch will 404
    out = {}
    if os.path.exists("round29_candidates.json"):
        out = json.load(open("round29_candidates.json"))
    for key, tid in resolved.items():
        if key in out and "theorem" in out[key]:
            continue
        th = q.api("/theorems/" + tid)
        out[key] = {"theorem_id": tid, "theorem": th}
        print(key, tid, th.get("status"), th.get("theorem_name"), "_error" in th, flush=True)
        json.dump(out, open("round29_candidates.json", "w"), indent=1)
