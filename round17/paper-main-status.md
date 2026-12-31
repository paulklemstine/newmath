# Round 17 — main paper status

**File:** `/home/raver1975/newmath/paper/rational-scale-principle-paper.md`
**Line count:** 694 lines (within 500–700 target). **Date:** 2026-12-30.
**Existing files:** `quarter-scaled-zeros-paper.md` was read as the source draft and left unmodified; `~/lean` was never modified.

## What is in the draft
- Title/abstract and §1 introduction with status-labelled main theorems (Möbius scaling, smoothed \(B_2\) theorem using Round-13 family-384 RH audit, \(A_2/B_2/G_2\) tower, theta lattices, cusp quotients, Selberg/Maass cancellation, function-field inverse/class-group twists, Lean artifacts).
- §2 rational-scale principle and universal sharp-growth barrier; §3 Witten tower with exact rational/special values; §4 smoothed/unweighted \(B_2\) theorems, family-384 audit, numerical spectra and direct non-cancellation; §5 theta lattices; §6 cusp-form quotients; §7 Selberg/Maass divisor and cancellation; §8 function-field PID/class-group inverse theorems; §9 formalization scope; §10 honest open problems; updated references with only sources/URLs present in the existing paper or round reports.

## Unresolved issues / caveats explicitly marked in paper
- Unweighted \(B_2\) \(O(X^{1/8+\varepsilon})\) remains conditional on \((L_*)\) or mean-square (2.4); mean-square at \(\sigma=1/4\) is unproved (Round-16 reduction/numerics only).
- Smoothed \(B_2\) theorem uses published Zhai/Titchmarsh growth bounds not formalized by family 384; family-384 audit is external to `~/newmath/lean`.
- \(A_2/G_2\) error scales are conditional; \(G_2\) residue at \(1/5\) relies on Au's preprint (including Conjecture 5.6); negative-integer simplicity relies on Au Conjecture 1.3; \(Z_\Delta(0),Z_\Delta'(0)\) rely on Au–Onodera.
- Non-cancellation is numerical only (20 \(B_2\), 8 \(A_2\), 8 \(G_2\), 36 cusp values); explicit formula (3.7) not proved.
- Function-field untwisted class-character inverse (Conjecture 8.6) is not proved; genus-1 sees only \(h\).
- Selberg/Maass statements assume the standard Selberg divisor; no finite-dimensional Maass realization or positive arithmetic count is claimed.

## Proofreading checklist
1. Verify cross-reference labels after edits: Theorems 2.1–2.2, 3.1/3.4/3.6, 4.1/4.3, 5.1, Propositions 6.1/7.3/8.4, Theorems 7.1–7.2, 8.1/8.3/8.5, Conjecture 8.6.
2. Check formula numbering and internal citations ((3.4), (4.1)–(4.3), (8.2), (8.6)); confirm no stale reference to an old Theorem 4.2.
3. Re-check exact rational values against Round 13–16 reports and Lean `rational-scale` theorem names.
4. Confirm “classical vs new” wording and all status labels; ensure no unmarked numerical claim is presented as proof.
5. Check reference formatting/URLs (only pre-existing or report-sourced URLs used) and the internal-report path list.
