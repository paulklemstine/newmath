import Mathlib
import Definitions.Def_KissingNumber

set_option autoImplicit false
set_option maxRecDepth 20000
set_option linter.all false

namespace LeechKiss

def g : ℕ → ℕ
  | 0 => 0x800ae3
  | 1 => 0x8015c6
  | 2 => 0x216f
  | 3 => 0x42de
  | 4 => 0x85bc
  | 5 => 0x81019b
  | 6 => 0x820336
  | 7 => 0x84066c
  | 8 => 0x8063b
  | 9 => 0x900695
  | 10 => 0x2007c9
  | 11 => 0xc00571
  | _ => 0

def W : ℕ → ℕ → ℕ
  | 0, _ => 0
  | n+1, k => W n k ^^^ (if k.testBit n then g n else 0)

def w (k : ℕ) : ℕ := W 12 k

lemma W_xor (n a b : ℕ) : W n (a ^^^ b) = W n a ^^^ W n b := by
  induction n with
  | zero => simp [W]
  | succ n ih =>
    have h : (if (a ^^^ b).testBit n then g n else 0)
        = (if a.testBit n then g n else 0) ^^^ (if b.testBit n then g n else 0) := by
      rw [Nat.testBit_xor]
      cases a.testBit n <;> cases b.testBit n <;> simp
    simp only [W, ih, h]
    ac_rfl

def wt (m : ℕ) : ℕ := ((List.range 24).map (fun i => (m.testBit i).toNat)).sum

noncomputable def Wf (n k : ℕ) : ℕ :=
  Nat.rec (motive := fun _ => ℕ) 0 (fun i acc => cond (k.testBit i) (Nat.xor acc (g i)) acc) n

lemma Wf_eq (n k : ℕ) : Wf n k = W n k := by
  induction n with
  | zero => rfl
  | succ n ih =>
    change cond (k.testBit n) (Nat.xor (Wf n k) (g n)) (Wf n k) = W n k ^^^ (if k.testBit n then g n else 0)
    rw [ih]
    cases k.testBit n
    · simp
    · rfl

noncomputable def wtn (m n : ℕ) : ℕ :=
  Nat.rec (motive := fun _ => ℕ) 0 (fun i acc => Nat.add acc (Nat.land (Nat.shiftRight m i) 1)) n

lemma wtn_eq (m n : ℕ) : wtn m n = ((List.range n).map (fun i => (m.testBit i).toNat)).sum := by
  induction n with
  | zero => rfl
  | succ n ih =>
    change wtn m n + ((m >>> n) &&& 1) = _
    rw [ih, List.range_succ, List.map_append, List.sum_append, Nat.and_one_is_mod,
      Nat.shiftRight_eq_div_pow]
    simp [Nat.toNat_testBit]

lemma wtf_eq (m : ℕ) : wtn m 24 = wt m := wtn_eq m 24

noncomputable def good (k : ℕ) : Bool :=
  let t := wtn (Wf 12 k) 24
  (t == 0 && k == 0) || t == 8 || t == 12 || t == 16 || t == 24

noncomputable def chunk (s : ℕ) : Bool := (List.range 256).all (fun r => good (256 * s + r))

lemma chunks : (List.range 16).all chunk = true := by decide +kernel

lemma good_all (k : ℕ) (hk : k < 4096) : good k = true := by
  have h1 := List.all_eq_true.1 chunks (k / 256) (List.mem_range.2 (by omega))
  have h2 := List.all_eq_true.1 h1 (k % 256) (List.mem_range.2 (by omega))
  rwa [Nat.div_add_mod] at h2

def bit (k : ℕ) (i : Fin 24) : Bool := (w k).testBit i.val

def supp (k : ℕ) : Finset (Fin 24) := Finset.univ.filter (fun i => bit k i = true)

lemma sum_range_fin (f : ℕ → ℕ) (n : ℕ) : ((List.range n).map f).sum = ∑ i : Fin n, f i.val := by
  rw [Fin.sum_univ_eq_sum_range]
  induction n with
  | zero => simp
  | succ n ih => simp [List.range_succ, Finset.sum_range_succ, ih]

lemma card_supp (k : ℕ) : (supp k).card = wt (w k) := by
  unfold supp wt bit
  rw [sum_range_fin, Finset.card_filter]
  apply Finset.sum_congr rfl
  intro i _
  cases (w k).testBit i.val <;> simp

lemma supp_cases (k : ℕ) (hk : k < 4096) :
    ((supp k).card = 0 ∧ k = 0) ∨ (supp k).card = 8 ∨ (supp k).card = 12 ∨ (supp k).card = 16 ∨ (supp k).card = 24 := by
  have := good_all k hk
  rw [card_supp]
  simp only [good, Wf_eq, wtf_eq] at this
  simpa [w, or_assoc] using this

def chi (k : ℕ) (i : Fin 24) : ℤ := if bit k i then 1 else 0

lemma sum_chi (k : ℕ) : ∑ i, chi k i = ((supp k).card : ℤ) := by
  unfold chi supp
  rw [Finset.card_filter]
  push_cast
  rfl

def Mem (x : Fin 24 → ℤ) : Prop :=
  ∃ m : ℤ, (m = 0 ∨ m = 1) ∧ ∃ k < 4096, (∀ i, (4:ℤ) ∣ x i - m - 2 * chi k i) ∧ (8:ℤ) ∣ (∑ i, x i) - 4 * m

lemma big (x : Fin 24 → ℤ) (s : Finset (Fin 24)) (a : ℤ) (ha : 0 ≤ a)
    (h : ∀ i ∈ s, a ≤ (x i)^2) : s.card * a ≤ ∑ i, (x i)^2 := by
  calc (s.card : ℤ) * a = ∑ i ∈ s, a := by simp
    _ ≤ ∑ i ∈ s, (x i)^2 := Finset.sum_le_sum h
    _ ≤ ∑ i, (x i)^2 := Finset.sum_le_sum_of_subset_of_nonneg (Finset.subset_univ _) (fun i _ _ => sq_nonneg _)

lemma sq_ge (a b : ℤ) (hb : 0 ≤ b) (h : b ≤ a ∨ a ≤ -b) : b^2 ≤ a^2 := by
  rcases h with h | h <;> nlinarith

lemma min_norm (d : Fin 24 → ℤ) (m : ℤ) (k : ℕ) (hk : k < 4096)
    (h1 : ∀ i, (4:ℤ) ∣ d i - m - 2 * chi k i) (h2 : (8:ℤ) ∣ (∑ i, d i) - 4 * m)
    (hm : m = 0 ∨ m = 1) (hne : d ≠ 0) : 32 ≤ ∑ i, (d i)^2 := by
  have hc := supp_cases k hk
  rcases hm with rfl | rfl
  · rcases hc with ⟨h0, rfl⟩ | hc
    · have hz : ∀ i, (4:ℤ) ∣ d i := by
        intro i
        have : chi 0 i = 0 := by
          have : supp 0 = ∅ := Finset.card_eq_zero.1 h0
          have : bit 0 i = false := by
            by_contra hh
            have : i ∈ supp 0 := by simpa [supp] using hh
            simp [‹supp 0 = ∅›] at this
          simp [chi, this]
        have := h1 i
        rw [‹chi 0 i = 0›] at this
        simpa using this
      obtain ⟨i, hi⟩ := Function.ne_iff.1 hne
      simp only [Pi.zero_apply] at hi
      have hi4 := hz i
      by_cases h2' : ∃ j, j ≠ i ∧ d j ≠ 0
      · obtain ⟨j, hj, hj0⟩ := h2'
        have := big d {i, j} 16 (by norm_num) (by
          intro l hl
          have hl0 : d l ≠ 0 := by
            rcases Finset.mem_insert.1 hl with rfl | hl
            · exact hi
            · rw [Finset.mem_singleton.1 hl]; exact hj0
          have := hz l
          exact sq_ge (d l) 4 (by norm_num) (by omega))
        rw [Finset.card_pair hj.symm] at this
        simpa using this
      · have hs : ∑ l, d l = d i := by
          apply Finset.sum_eq_single i
          · intro b _ hb
            by_contra hb0
            exact h2' ⟨b, hb, hb0⟩
          · simp
        rw [hs] at h2
        have := big d {i} 64 (by norm_num) (by
          intro l hl
          rw [Finset.mem_singleton.1 hl]
          exact sq_ge (d i) 8 (by norm_num) (by omega))
        simp at this
        have h64 : (d i)^2 ≤ ∑ l, (d l)^2 :=
          Finset.single_le_sum (f := fun l => (d l)^2) (fun _ _ => sq_nonneg _) (Finset.mem_univ i)
        omega
    · have := big d (supp k) 4 (by norm_num) (by
        intro i hi
        have hb : bit k i = true := by simpa [supp] using hi
        have := h1 i
        simp [chi, hb] at this
        exact sq_ge (d i) 2 (by norm_num) (by omega))
      have h8 : 8 ≤ (supp k).card := by omega
      omega
  · have hodd : ∀ i ∈ (Finset.univ : Finset (Fin 24)), (1:ℤ) ≤ (d i)^2 := by
      intro i _
      have := h1 i
      exact sq_ge (d i) 1 (by norm_num) (by unfold chi at this; split at this <;> omega)
    by_cases h3 : ∃ i, 3 ≤ d i ∨ d i ≤ -3
    · obtain ⟨i, hi⟩ := h3
      have h9 : 9 ≤ (d i)^2 := sq_ge (d i) 3 (by norm_num) hi
      have e := Finset.sum_erase_add Finset.univ (fun l => (d l)^2) (Finset.mem_univ i)
      have : ∑ l ∈ Finset.univ.erase i, (1:ℤ) ≤ ∑ l ∈ Finset.univ.erase i, (d l)^2 :=
        Finset.sum_le_sum (fun l _ => hodd l (Finset.mem_univ _))
      simp at this
      omega
    · exfalso
      have hd : ∀ i, d i = 1 - 2 * chi k i := by
        intro i
        have := h1 i
        have h4 : ¬ (3 ≤ d i ∨ d i ≤ -3) := fun h => h3 ⟨i, h⟩
        unfold chi at this ⊢
        split at this <;> rename_i hb <;> simp [hb] <;> omega
      have : ∑ i, d i = 24 - 2 * ((supp k).card : ℤ) := by
        simp only [hd, Finset.sum_sub_distrib, ← Finset.mul_sum, sum_chi]
        simp
      rw [this] at h2
      omega

lemma inner_bound (x y : Fin 24 → ℤ) (hx : Mem x) (hy : Mem y) (hxy : x ≠ y)
    (nx : ∑ i, (x i)^2 = 32) (ny : ∑ i, (y i)^2 = 32) : ∑ i, x i * y i ≤ 16 := by
  obtain ⟨m, hm, a, ha, h1, h2⟩ := hx
  obtain ⟨n, hn, b, hb, h3, h4⟩ := hy
  have hk : a ^^^ b < 4096 := Nat.xor_lt_two_pow (n := 12) ha hb
  have hchi : ∀ i, chi (a ^^^ b) i = chi a i + chi b i - 2 * (chi a i * chi b i) := by
    intro i
    unfold chi bit w
    rw [W_xor, Nat.testBit_xor]
    cases (W 12 a).testBit i.val <;> cases (W 12 b).testBit i.val <;> simp
  have key : 32 ≤ ∑ i, (x i - y i)^2 := by
    have hne : (fun i => x i - y i) ≠ 0 := by
      intro h
      apply hxy
      funext i
      have := congrFun h i
      simp at this
      omega
    have hsum : ∑ i, (x i - y i) = (∑ i, x i) - ∑ i, y i := Finset.sum_sub_distrib _ _
    -- parity class of the difference
    have h01 : ∀ i, chi a i = 0 ∨ chi a i = 1 := fun i => by unfold chi; split <;> simp
    have h01' : ∀ i, chi b i = 0 ∨ chi b i = 1 := fun i => by unfold chi; split <;> simp
    by_cases hmn : m = n
    · apply min_norm (fun i => x i - y i) 0 (a ^^^ b) hk _ _ (Or.inl rfl) hne
      · intro i
        have e1 := h1 i
        have e2 := h3 i
        rw [hchi]
        rcases h01 i with p | p <;> rcases h01' i with q | q <;> simp only [p, q] at e1 e2 ⊢ <;> omega
      · rw [hsum]; omega
    · have flip : ∀ (u v : Fin 24 → ℤ) (c c' : ℕ), c < 4096 → c' < 4096 →
          (∀ i, (4:ℤ) ∣ u i - 1 - 2 * chi c i) → (8:ℤ) ∣ (∑ i, u i) - 4 * 1 →
          (∀ i, (4:ℤ) ∣ v i - 0 - 2 * chi c' i) → (8:ℤ) ∣ (∑ i, v i) - 4 * 0 →
          (∀ i, chi (c ^^^ c') i = chi c i + chi c' i - 2 * (chi c i * chi c' i)) →
          (fun i => u i - v i) ≠ 0 → 32 ≤ ∑ i, (u i - v i)^2 := by
        intro u v c c' hc hc' u1 u2 v1 v2 hx' hne'
        apply min_norm (fun i => u i - v i) 1 (c ^^^ c') (Nat.xor_lt_two_pow (n := 12) hc hc') _ _ (Or.inr rfl) hne'
        · intro i
          have e1 := u1 i
          have e2 := v1 i
          rw [hx']
          have p01 : chi c i = 0 ∨ chi c i = 1 := by unfold chi; split <;> simp
          have q01 : chi c' i = 0 ∨ chi c' i = 1 := by unfold chi; split <;> simp
          rcases p01 with p | p <;> rcases q01 with q | q <;> simp only [p, q] at e1 e2 ⊢ <;> omega
        · rw [Finset.sum_sub_distrib]; omega
      rcases hm with rfl | rfl <;> rcases hn with rfl | rfl
      · exact absurd rfl hmn
      · have hchi' : ∀ i, chi (b ^^^ a) i = chi b i + chi a i - 2 * (chi b i * chi a i) := by
          intro i; rw [Nat.xor_comm, hchi]; ring
        have := flip y x b a hb ha h3 h4 h1 h2 hchi' (by
          intro h; apply hne; funext i; have := congrFun h i; simp at this ⊢; omega)
        have e : ∑ i, (y i - x i)^2 = ∑ i, (x i - y i)^2 :=
          Finset.sum_congr rfl (fun i _ => by ring)
        rwa [e] at this
      · exact flip x y a b ha hb h1 h2 h3 h4 hchi hne
      · exact absurd rfl hmn
  have e : ∑ i, (x i - y i)^2 = (∑ i, (x i)^2) + (∑ i, (y i)^2) - 2 * ∑ i, x i * y i := by
    rw [Finset.mul_sum, ← Finset.sum_add_distrib, ← Finset.sum_sub_distrib]
    exact Finset.sum_congr rfl (fun i _ => by ring)
  omega

/- type A -/
attribute [local irreducible] Finset.range

def octads : Finset ℕ := (Finset.range 4096).filter (fun k => wt (w k) = 8)
lemma card_octads : octads.card = 759 := by
  have h : ((Finset.range 4096).filter (fun k => wtn (Wf 12 k) 24 = 8)).card = 759 := by decide +kernel
  unfold octads w
  simpa only [Wf_eq, wtf_eq] using h
attribute [irreducible] W

def piv (k : ℕ) : Fin 24 := if h : (supp k).Nonempty then (supp k).min' h else 0

def ev (k : ℕ) (T : Finset (Fin 24)) : Finset (Fin 24) := if Even T.card then T else insert (piv k) T

def vA (p : Σ _ : ℕ, Finset (Fin 24)) : Fin 24 → ℤ :=
  fun i => if bit p.1 i then (if i ∈ ev p.1 p.2 then -2 else 2) else 0

def idxA : Finset (Σ _ : ℕ, Finset (Fin 24)) := octads.sigma (fun k => ((supp k).erase (piv k)).powerset)

lemma octad_facts (k : ℕ) (hk : k ∈ octads) : k < 4096 ∧ (supp k).card = 8 ∧ piv k ∈ supp k := by
  unfold octads at hk
  rw [Finset.mem_filter, Finset.mem_range] at hk
  have h8 : (supp k).card = 8 := by rw [card_supp]; exact hk.2
  have hne : (supp k).Nonempty := Finset.card_pos.1 (by omega)
  refine ⟨hk.1, h8, ?_⟩
  unfold piv
  rw [dif_pos hne]
  exact Finset.min'_mem _ _

attribute [irreducible] octads

lemma card_idxA : idxA.card = 97152 := by
  unfold idxA
  rw [Finset.card_sigma]
  have : ∀ k ∈ octads, ((supp k).erase (piv k)).powerset.card = 128 := by
    intro k hk
    obtain ⟨_, h8, hp⟩ := octad_facts k hk
    rw [Finset.card_powerset, Finset.card_erase_of_mem hp, h8]
    norm_num
  rw [Finset.sum_congr rfl this, Finset.sum_const, card_octads, smul_eq_mul]

lemma ev_sub (p : Σ _ : ℕ, Finset (Fin 24)) (hp : p ∈ idxA) : ev p.1 p.2 ⊆ supp p.1 ∧ Even (ev p.1 p.2).card ∧ (ev p.1 p.2).erase (piv p.1) = p.2 := by
  unfold idxA at hp
  rw [Finset.mem_sigma, Finset.mem_powerset] at hp
  obtain ⟨hk, hT⟩ := hp
  obtain ⟨_, _, hpv⟩ := octad_facts p.1 hk
  have hnp : piv p.1 ∉ p.2 := fun h => (Finset.mem_erase.1 (hT h)).1 rfl
  have hsub : p.2 ⊆ supp p.1 := hT.trans (Finset.erase_subset _ _)
  unfold ev
  split
  · rename_i he
    exact ⟨hsub, he, Finset.erase_eq_of_notMem hnp⟩
  · rename_i he
    refine ⟨Finset.insert_subset hpv hsub, ?_, Finset.erase_insert hnp⟩
    rw [Finset.card_insert_of_notMem hnp]
    exact Nat.even_add_one.2 he

lemma k_of_supp (a b : ℕ) (ha : a < 4096) (hb : b < 4096) (h : ∀ i, bit a i = bit b i) : a = b := by
  have hk : a ^^^ b < 4096 := Nat.xor_lt_two_pow (n := 12) ha hb
  have h0 : supp (a ^^^ b) = ∅ := by
    unfold supp
    rw [Finset.filter_eq_empty_iff]
    intro i _
    have := h i
    unfold bit w at this ⊢
    rw [W_xor, Nat.testBit_xor, this]
    simp
  rcases supp_cases _ hk with ⟨_, h'⟩ | h'
  · exact Nat.xor_eq_zero_iff.1 h'
  · rw [h0] at h'; simp at h'

lemma factsA (p : Σ _ : ℕ, Finset (Fin 24)) (hp : p ∈ idxA) : Mem (vA p) ∧ ∑ i, (vA p i)^2 = 32 ∧ (Finset.univ.filter (fun i => vA p i = 0)).card = 16 := by
  obtain ⟨hsub, hev, _⟩ := ev_sub p hp
  have hk : p.1 ∈ octads := by
    unfold idxA at hp; exact (Finset.mem_sigma.1 hp).1
  obtain ⟨hlt, h8, _⟩ := octad_facts p.1 hk
  have hv : ∀ i, vA p i = 2 * chi p.1 i - 4 * (if i ∈ ev p.1 p.2 then 1 else 0) := by
    intro i
    unfold vA chi
    by_cases hb : bit p.1 i = true
    · simp [hb]; split <;> rfl
    · have : i ∉ ev p.1 p.2 := fun h => hb (by simpa [supp] using hsub h)
      simp [hb, this]
  refine ⟨⟨0, Or.inl rfl, p.1, hlt, ?_, ?_⟩, ?_, ?_⟩
  · intro i
    rw [hv]; split <;> omega
  · have : ∑ i, vA p i = 16 - 4 * ((ev p.1 p.2).card : ℤ) := by
      simp only [hv, Finset.sum_sub_distrib, ← Finset.mul_sum, sum_chi, h8]
      simp
    rw [this]
    obtain ⟨r, hr⟩ := hev
    rw [hr]; push_cast; omega
  · have : ∀ i, (vA p i)^2 = 4 * chi p.1 i := by
      intro i
      unfold vA chi
      split
      · split <;> norm_num
      · norm_num
    simp only [this, ← Finset.mul_sum, sum_chi, h8]
    norm_num
  · have : (Finset.univ.filter (fun i => vA p i = 0)) = (supp p.1)ᶜ := by
      ext i
      simp only [Finset.mem_filter, Finset.mem_univ, true_and, Finset.mem_compl, supp, vA]
      by_cases hb : bit p.1 i = true
      · simp [hb]; split <;> norm_num
      · simp [hb]
    rw [this, Finset.card_compl, h8]
    simp

lemma injA : Set.InjOn vA idxA := by
  intro p hp q hq h
  have kp : p.1 ∈ octads := by
    have := Finset.mem_coe.1 hp; unfold idxA at this; exact (Finset.mem_sigma.1 this).1
  have kq : q.1 ∈ octads := by
    have := Finset.mem_coe.1 hq; unfold idxA at this; exact (Finset.mem_sigma.1 this).1
  have hb : ∀ i, bit p.1 i = bit q.1 i := by
    intro i
    have := congrFun h i
    unfold vA at this
    cases h1 : bit p.1 i <;> cases h2 : bit q.1 i <;> simp [h1, h2] at this ⊢
    · split at this <;> omega
    · split at this <;> omega
  have hk : p.1 = q.1 := k_of_supp _ _ (octad_facts _ kp).1 (octad_facts _ kq).1 hb
  have hE : ev p.1 p.2 = ev q.1 q.2 := by
    ext i
    have hs1 := (ev_sub p hp).1
    have hs2 := (ev_sub q hq).1
    have := congrFun h i
    unfold vA at this
    rw [← hb i] at this
    cases h1 : bit p.1 i
    · constructor
      · intro hi
        have : bit p.1 i = true := by simpa [supp] using hs1 hi
        simp [h1] at this
      · intro hi
        have : bit q.1 i = true := by simpa [supp] using hs2 hi
        rw [← hb i, h1] at this
        simp at this
    · simp only [h1, if_true] at this
      by_cases x : i ∈ ev p.1 p.2 <;> by_cases y : i ∈ ev q.1 q.2 <;> simp [x, y] at this ⊢
  have h2 : p.2 = q.2 := by
    rw [← (ev_sub p hp).2.2, ← (ev_sub q hq).2.2, hE, hk]
  obtain ⟨p1, p2⟩ := p
  obtain ⟨q1, q2⟩ := q
  simp only at hk h2
  subst hk h2
  rfl

/- type B -/
def vB (p : ℕ × Fin 24) : Fin 24 → ℤ :=
  fun i => (1 - 2 * chi p.1 i) * (if i = p.2 then -3 else 1)

def idxB : Finset (ℕ × Fin 24) := Finset.range 4096 ×ˢ Finset.univ

lemma factsB (p) (hp : p ∈ idxB) : Mem (vB p) ∧ ∑ i, (vB p i)^2 = 32 ∧ (Finset.univ.filter (fun i => vB p i = 0)).card = 0 := by
  have hlt : p.1 < 4096 := by
    unfold idxB at hp; exact Finset.mem_range.1 (Finset.mem_product.1 hp).1
  have h01 : ∀ i, chi p.1 i = 0 ∨ chi p.1 i = 1 := fun i => by unfold chi; split <;> simp
  refine ⟨⟨1, Or.inr rfl, p.1, hlt, ?_, ?_⟩, ?_, ?_⟩
  · intro i
    unfold vB
    rcases h01 i with h | h <;> rw [h] <;> split <;> omega
  · have hv : ∀ i, vB p i = (1 - 2 * chi p.1 i) - (if i = p.2 then 4 * (1 - 2 * chi p.1 i) else 0) := by
      intro i; unfold vB; split <;> ring
    have : ∑ i, vB p i = 24 - 2 * ((supp p.1).card : ℤ) - 4 * (1 - 2 * chi p.1 p.2) := by
      simp only [hv, Finset.sum_sub_distrib, ← Finset.mul_sum, sum_chi, Finset.sum_ite_eq', Finset.mem_univ, if_true]
      simp
    rw [this]
    have := supp_cases _ hlt
    rcases h01 p.2 with h | h <;> rw [h] <;> omega
  · have : ∀ i, (vB p i)^2 = 1 + (if i = p.2 then 8 else 0) := by
      intro i
      unfold vB
      rcases h01 i with h | h <;> rw [h] <;> split <;> norm_num
    simp only [this, Finset.sum_add_distrib, Finset.sum_ite_eq', Finset.mem_univ, if_true]
    simp
  · rw [Finset.card_eq_zero, Finset.filter_eq_empty_iff]
    intro i _
    unfold vB
    rcases h01 i with h | h <;> rw [h] <;> split <;> norm_num

lemma injB : Set.InjOn vB idxB := by
  intro p hp q hq h
  have hp1 : p.1 < 4096 := by
    have := Finset.mem_coe.1 hp; unfold idxB at this; exact Finset.mem_range.1 (Finset.mem_product.1 this).1
  have hq1 : q.1 < 4096 := by
    have := Finset.mem_coe.1 hq; unfold idxB at this; exact Finset.mem_range.1 (Finset.mem_product.1 this).1
  have h01 : ∀ k i, chi k i = 0 ∨ chi k i = 1 := fun k i => by unfold chi; split <;> simp
  have hj : p.2 = q.2 := by
    by_contra hne
    have := congrFun h p.2
    unfold vB at this
    rw [if_pos rfl, if_neg hne] at this
    rcases h01 p.1 p.2 with a | a <;> rcases h01 q.1 p.2 with b | b <;> rw [a, b] at this <;> omega
  have hk : p.1 = q.1 := by
    apply k_of_supp _ _ hp1 hq1
    intro i
    have := congrFun h i
    unfold vB at this
    rw [← hj] at this
    have e : chi p.1 i = chi q.1 i := by
      rcases h01 p.1 i with a | a <;> rcases h01 q.1 i with b | b <;> rw [a, b] at this ⊢ <;>
        split at this <;> omega
    unfold chi at e
    cases h1 : bit p.1 i <;> cases h2 : bit q.1 i <;> simp [h1, h2] at e ⊢
  exact Prod.ext hk hj

/- type C -/
def sg (b : Bool) : ℤ := if b then 4 else -4

def vC (p : (Fin 24 × Fin 24) × (Bool × Bool)) : Fin 24 → ℤ :=
  fun i => if i = p.1.1 then sg p.2.1 else if i = p.1.2 then sg p.2.2 else 0

def idxC : Finset ((Fin 24 × Fin 24) × (Bool × Bool)) :=
  (Finset.univ.filter (fun q : Fin 24 × Fin 24 => q.1 < q.2)) ×ˢ Finset.univ

lemma card_idxC : idxC.card = 1104 := by decide +kernel

lemma factsC (p) (hp : p ∈ idxC) : Mem (vC p) ∧ ∑ i, (vC p i)^2 = 32 ∧ (Finset.univ.filter (fun i => vC p i = 0)).card = 22 := by
  have hlt : p.1.1 < p.1.2 := by
    unfold idxC at hp; exact (Finset.mem_filter.1 (Finset.mem_product.1 hp).1).2
  have hne : p.1.1 ≠ p.1.2 := ne_of_lt hlt
  have hv : ∀ i, vC p i = (if i = p.1.1 then sg p.2.1 else 0) + (if i = p.1.2 then sg p.2.2 else 0) := by
    intro i
    unfold vC
    by_cases h1 : i = p.1.1
    · subst h1; simp [hne]
    · simp [h1]
  have s4 : ∀ b, sg b = 4 ∨ sg b = -4 := fun b => by cases b <;> simp [sg]
  refine ⟨⟨0, Or.inl rfl, 0, by norm_num, ?_, ?_⟩, ?_, ?_⟩
  · intro i
    have : chi 0 i = 0 := by
      have h0 : w 0 = 0 := by decide +kernel
      simp [chi, bit, h0]
    rw [this]
    unfold vC
    rcases s4 p.2.1 with a | a <;> rcases s4 p.2.2 with b | b <;> rw [a, b] <;> split_ifs <;> omega
  · simp only [hv, Finset.sum_add_distrib, Finset.sum_ite_eq', Finset.mem_univ, if_true]
    rcases s4 p.2.1 with a | a <;> rcases s4 p.2.2 with b | b <;> rw [a, b] <;> omega
  · have : ∀ i, (vC p i)^2 = (if i = p.1.1 then 16 else 0) + (if i = p.1.2 then 16 else 0) := by
      intro i
      rw [hv]
      by_cases h1 : i = p.1.1
      · subst h1
        rcases s4 p.2.1 with a | a <;> simp [hne, a]
      · by_cases h2 : i = p.1.2
        · rcases s4 p.2.2 with a | a <;> simp [h2, hne.symm, a]
        · simp [h1, h2]
    simp only [this, Finset.sum_add_distrib, Finset.sum_ite_eq', Finset.mem_univ, if_true]
    norm_num
  · have : (Finset.univ.filter (fun i => vC p i = 0)) = ({p.1.1, p.1.2} : Finset (Fin 24))ᶜ := by
      ext i
      simp only [Finset.mem_filter, Finset.mem_univ, true_and, Finset.mem_compl, Finset.mem_insert, Finset.mem_singleton, vC]
      by_cases h1 : i = p.1.1
      · rcases s4 p.2.1 with a | a <;> simp [h1, a]
      · by_cases h2 : i = p.1.2
        · rcases s4 p.2.2 with a | a <;> simp [h2, hne.symm, a]
        · simp [h1, h2]
          try exact Finset.mem_filter.2 ⟨Finset.mem_univ _, by rw [if_neg h1, if_neg h2]⟩
    rw [this, Finset.card_compl, Finset.card_pair hne]
    simp

lemma injC : Set.InjOn vC idxC := by
  intro p hp q hq h
  have hp1 : p.1.1 < p.1.2 := by
    have := Finset.mem_coe.1 hp; unfold idxC at this; exact (Finset.mem_filter.1 (Finset.mem_product.1 this).1).2
  have hq1 : q.1.1 < q.1.2 := by
    have := Finset.mem_coe.1 hq; unfold idxC at this; exact (Finset.mem_filter.1 (Finset.mem_product.1 this).1).2
  have s4 : ∀ b, sg b ≠ 0 := fun b => by cases b <;> simp [sg]
  have sgi : ∀ a b, sg a = sg b → a = b := fun a b => by cases a <;> cases b <;> simp [sg]
  have nz : ∀ (r : (Fin 24 × Fin 24) × (Bool × Bool)) i, vC r i ≠ 0 ↔ i = r.1.1 ∨ i = r.1.2 := by
    intro r i
    unfold vC
    by_cases h1 : i = r.1.1
    · simp [h1, s4]
    · by_cases h2 : i = r.1.2
      · rw [if_neg h1, if_pos h2]; simp [h2, s4]
      · simp [h1, h2]
  have mem : ∀ i, (i = p.1.1 ∨ i = p.1.2) ↔ (i = q.1.1 ∨ i = q.1.2) := by
    intro i; rw [← nz, ← nz, h]
  have m1 := (mem p.1.1).1 (Or.inl rfl)
  have m2 := (mem p.1.2).1 (Or.inr rfl)
  have m3 := (mem q.1.1).2 (Or.inl rfl)
  have m4 := (mem q.1.2).2 (Or.inr rfl)
  have e1 : p.1.1 = q.1.1 := by omega
  have e2 : p.1.2 = q.1.2 := by omega
  have v1 := congrFun h p.1.1
  have v2 := congrFun h p.1.2
  unfold vC at v1 v2
  rw [← e1, ← e2] at v1 v2
  rw [if_pos rfl, if_pos rfl] at v1
  rw [if_neg (ne_of_gt hp1), if_pos rfl, if_neg (ne_of_gt hp1), if_pos rfl] at v2
  exact Prod.ext (Prod.ext e1 e2) (Prod.ext (sgi _ _ v1) (sgi _ _ v2))

def V : Finset (Fin 24 → ℤ) := idxA.image vA ∪ idxB.image vB ∪ idxC.image vC

lemma card_V : V.card = 196560 := by
  have zA : ∀ x ∈ idxA.image vA, (Finset.univ.filter (fun i => x i = 0)).card = 16 := by
    intro x hx; obtain ⟨p, hp, rfl⟩ := Finset.mem_image.1 hx; exact (factsA p hp).2.2
  have zB : ∀ x ∈ idxB.image vB, (Finset.univ.filter (fun i => x i = 0)).card = 0 := by
    intro x hx; obtain ⟨p, hp, rfl⟩ := Finset.mem_image.1 hx; exact (factsB p hp).2.2
  have zC : ∀ x ∈ idxC.image vC, (Finset.univ.filter (fun i => x i = 0)).card = 22 := by
    intro x hx; obtain ⟨p, hp, rfl⟩ := Finset.mem_image.1 hx; exact (factsC p hp).2.2
  unfold V
  rw [Finset.card_union_of_disjoint, Finset.card_union_of_disjoint,
    Finset.card_image_of_injOn injA, Finset.card_image_of_injOn injB, Finset.card_image_of_injOn injC,
    card_idxA, card_idxC]
  · have : idxB.card = 98304 := by
      unfold idxB; rw [Finset.card_product, Finset.card_range, Finset.card_univ, Fintype.card_fin]
    rw [this]
  · rw [Finset.disjoint_left]
    intro x h1 h2
    have := zA x h1
    have := zB x h2
    omega
  · rw [Finset.disjoint_left]
    intro x h1 h2
    have := zC x h2
    rcases Finset.mem_union.1 h1 with h | h
    · have := zA x h; omega
    · have := zB x h; omega

lemma V_facts (x) (hx : x ∈ V) : Mem x ∧ ∑ i, (x i)^2 = 32 := by
  unfold V at hx
  rcases Finset.mem_union.1 hx with h | h
  · rcases Finset.mem_union.1 h with h | h
    · obtain ⟨p, hp, rfl⟩ := Finset.mem_image.1 h; exact ⟨(factsA p hp).1, (factsA p hp).2.1⟩
    · obtain ⟨p, hp, rfl⟩ := Finset.mem_image.1 h; exact ⟨(factsB p hp).1, (factsB p hp).2.1⟩
  · obtain ⟨p, hp, rfl⟩ := Finset.mem_image.1 h; exact ⟨(factsC p hp).1, (factsC p hp).2.1⟩

noncomputable def emb (x : Fin 24 → ℤ) : KissingNumber.Ambient 24 :=
  WithLp.toLp 2 (fun i => (x i : ℝ) / Real.sqrt 32)

lemma inner_emb (x y : Fin 24 → ℤ) : inner ℝ (emb x) (emb y) = ((∑ i, x i * y i : ℤ) : ℝ) / 32 := by
  rw [PiLp.inner_apply]
  push_cast
  rw [Finset.sum_div]
  refine Finset.sum_congr rfl (fun i _ => ?_)
  have h : Real.sqrt 32 * Real.sqrt 32 = 32 := Real.mul_self_sqrt (by norm_num)
  simp [emb]
  rw [div_mul_div_comm, h, mul_comm]

lemma emb_inj : Function.Injective emb := by
  intro x y h
  funext i
  have := congrArg (fun v : KissingNumber.Ambient 24 => v i) h
  simp [emb] at this
  exact_mod_cast this

theorem main : (196560 : ℕ∞) ≤ KissingNumber.kissingNumber 24 := by
  let C : KissingNumber.KissingConfig 24 :=
    { points := V.image emb
      unit_norm := by
        intro z hz
        obtain ⟨x, hx, rfl⟩ := Finset.mem_image.1 hz
        have h : ‖emb x‖^2 = 1 := by
          rw [← real_inner_self_eq_norm_sq, inner_emb]
          have : ∑ i, x i * x i = 32 := by
            rw [← (V_facts x hx).2]; exact Finset.sum_congr rfl (fun i _ => by ring)
          rw [this]; norm_num
        exact (pow_eq_one_iff_of_nonneg (norm_nonneg _) two_ne_zero).1 h
      inner_le := by
        intro z hz z' hz' hne
        obtain ⟨x, hx, rfl⟩ := Finset.mem_image.1 hz
        obtain ⟨y, hy, rfl⟩ := Finset.mem_image.1 hz'
        have hxy : x ≠ y := fun h => hne (by rw [h])
        have := inner_bound x y (V_facts x hx).1 (V_facts y hy).1 hxy (V_facts x hx).2 (V_facts y hy).2
        rw [inner_emb]
        have : ((∑ i, x i * y i : ℤ) : ℝ) ≤ 16 := by exact_mod_cast this
        linarith }
  have hc : C.points.card = 196560 := by
    show (V.image emb).card = 196560
    rw [Finset.card_image_of_injective _ emb_inj, card_V]
  refine le_trans ?_ (le_iSup (fun C : KissingNumber.KissingConfig 24 => (C.points.card : ℕ∞)) C)
  simp only [hc]
  exact le_of_eq (by norm_num)

end LeechKiss

theorem solution : (196560 : ℕ∞) ≤ KissingNumber.kissingNumber 24 := LeechKiss.main
