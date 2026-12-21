import Lib.WittJet.Expansion
import Lib.WittJet.Disc

/-!
# From light terms in a frame to order along a plane

This is the two-change argument of §5 in rational-flag-bound.md,
over the jet rings of lsernau/abc-lean at
6b1a33c1a32933e35fb9584b09ac00f74f4eea16.

The assumptions include the small coefficients in the original frame,
triangular factorization identities, bounds on the changes of variables,
and the degree bounds. The external arithmetic theorem and the Collatz
applications are outside this file.
-/

open WittJet MvPolynomial Valuation Matrix

noncomputable section
namespace RationalFlag

variable {p n : ℕ} {K S ι : Type} [Field K] [CommRing S] [Algebra K S]
  [Fintype ι] {Q : JetRing K ι n}

/-- A bound for the weight in a possibly nonconstant, signed system. -/
theorem balanced_bound {e : ℕ} {w : ι → ℝ} {δ J : ℝ}
    (hw : ∀ i, |w i| ≤ J)
    (hQ : ∀ I ∈ Q.support, ∀ i, (multidegree p I i : ℝ) ∈
      Set.Icc ((1 - 2 * δ) * e) (e : ℝ)) :
    Q ∈ weightLE K (coordWeight p n w)
      (e * ((∑ i, w i) + 2 * δ * Fintype.card ι * J)) := by
  refine MvPolynomial.mem_weightLE.2 fun I hI ↦ ?_
  have le (i) : multidegree p I i • w i ≤ e * (w i + 2 * δ * J) := by
    rw [nsmul_eq_mul]
    obtain ⟨hlo, hhi⟩ := Set.mem_Icc.1 (hQ I hI i)
    have nonneg : 0 ≤ (e : ℝ) - multidegree p I i := sub_nonneg.2 hhi
    have bound : (e : ℝ) - multidegree p I i ≤ 2 * δ * e := by linarith
    have Jpos : 0 ≤ J := (abs_nonneg _).trans (hw i)
    have neg : -w i ≤ J := (neg_le_abs _).trans (hw i)
    nlinarith only [mul_le_mul_of_nonneg_left neg nonneg, mul_le_mul_of_nonneg_right bound Jpos]
  rw [weight_eq_sum_multidegree_smul]
  refine (Finset.sum_le_sum (s := Finset.univ) fun i _ ↦ le i).trans_eq ?_
  simp only [← Finset.mul_sum, Finset.sum_add_distrib, Finset.sum_const, Finset.card_univ,
    nsmul_eq_mul]
  ring

variable [DecidableEq ι] [Fact p.Prime] {v : Valuation S NNReal} [v.IsTrivialOn K]

/-- The first transformation is `U`, the inverse of the upper factor.
The next transformation uses `W`, the inverse of the lower factor `L`.
The function `a` is zero on the initial blocks and γ on the transverse ones.
Only inequalities on the supports of the matrices are needed. -/
theorem order_on_plane
    {Y U L W : Matrix ι ι (WittVector p S)} {ξ : ι → WittVector p S}
    {t a : ι → ℝ} {β γ r c₁ c₂ : ℝ} {d k : ℕ}
    (hγ : 0 < γ) (ha : ∀ i, a i ≤ γ)
    (hu : Y * U = L) (hw : L * W = 1)
    (upper : ∀ i j, U i j ≠ 0 → t i ≤ t j)
    (lower : ∀ i j, L i j ≠ 0 → t j - a j ≤ t i - a i)
    (base : ∀ i, ξ i ≠ 0 → a i ≤ 0)
    (degree : Q ∈ totalWeightLE p K n k)
    (bound : Q ∈ weightLE K (coordWeight p n (fun i ↦ t i - a i)) β)
    (hc₁ : 0 ≤ c₁) (hc₂ : 0 ≤ c₂)
    (uSize : ∀ i j, v.WittSizeLE K n c₁ (U i j))
    (wSize : ∀ i j, v.WittSizeLE K n c₂ (W i j))
    (xSize : ∀ i, v.WittSizeLE K n c₂ (ξ i))
    (light : v.HasSmallTerms K p t (.Iic (β + d * γ)) r (frameExpansion 0 Y Q)) :
    v.HasOrderAt (L *ᵥ ξ) d (r + k * c₁ + k * c₂) Q := by
  have h₁ : v.HasSmallTerms K p t (.Iic (β + d * γ)) (r + k * c₁)
      (frameExpansion 0 L Q) := by
    have e : frameExpansion (0 : ι → WittVector p S) U (frameExpansion 0 Y Q) =
        frameExpansion 0 L Q := by
      simp [frameExpansion_frameExpansion, WittVector.map_id, hu]
    rw [← e]
    exact hasSmallTerms_frameExpansion light (.Iic _) (frameExpansion_mem_totalWeightLE degree)
      hc₁ (fun _ ↦ WittVector.IsIsobaricBelow.zero) uSize (by simp) upper
  have h₂ : frameExpansion (0 : ι → WittVector p S) L Q ∈
      weightLE S (coordWeight p n (fun i ↦ t i - a i)) β :=
    frameExpansion_mem_weightLE (by simp) lower bound
  have h₃ : v.HasSmallTerms K p a (.Iio (d * γ)) (r + k * c₁)
      (frameExpansion 0 L Q) := by
    refine h₁.of_mem_weightLE (.Iic _) (by simp) h₂ ?_
    intro b hb
    simp only [Set.mem_Iio, Set.mem_Iic] at *
    linarith only [hb]
  have h₄ : v.HasSmallTerms K p (fun _ : ι ↦ γ) (.Iio (d * γ))
      (r + k * c₁ + k * c₂) (frameExpansion ξ W (frameExpansion 0 L Q)) :=
    hasSmallTerms_frameExpansion h₃ (.Iio _) (frameExpansion_mem_totalWeightLE degree)
      hc₂ xSize wSize base (fun i _ _ ↦ ha i)
  have e : frameExpansion ξ W (frameExpansion 0 L Q) = translate n (L *ᵥ ξ) Q := by
    simp [frameExpansion_frameExpansion, WittVector.map_id, hw, frameExpansion_one]
  rw [e] at h₄
  intro I hI
  refine h₄ I ?_
  rw [weight_coordWeight_const, nsmul_eq_mul, Set.mem_Iio]
  exact mul_lt_mul_of_pos_right (by exact_mod_cast (show monomialWeight p I < d from hI)) hγ

/-- Exact order and cutoff of (10)–(14) for a nonempty set of
transverse blocks. Here `P` is usually `p ^ (n - 1)`, with `n` the Witt
depth. The dimension is `Fintype.card ι`. -/
theorem order_at_gap {Y U L W : Matrix ι ι (WittVector p S)} {ξ : ι → WittVector p S}
    {t : ι → ℝ} {γ δ J r c₁ c₂ : ℝ} {B P : ℕ}
    (T : Finset ι) (hT : T.Nonempty) (hγ : 0 < γ)
    (gap : ∀ i ∈ T, ∀ j ∉ T, t j + γ ≤ t i)
    (hu : Y * U = L) (hw : L * W = 1)
    (upper : ∀ i j, U i j ≠ 0 → t i ≤ t j)
    (lower : ∀ i j, L i j ≠ 0 → t j ≤ t i)
    (base : ∀ i ∈ T, ξ i = 0)
    (ht : ∀ i, |t i - (if i ∈ T then γ else 0)| ≤ J)
    (balanced : ∀ I ∈ Q.support, ∀ i, (multidegree p I i : ℝ) ∈
      Set.Icc ((1 - 2 * δ) * (B * P : ℕ)) (↑(B * P : ℕ) : ℝ))
    (hc₁ : 0 ≤ c₁) (hc₂ : 0 ≤ c₂)
    (uSize : ∀ i j, v.WittSizeLE K n c₁ (U i j))
    (wSize : ∀ i j, v.WittSizeLE K n c₂ (W i j))
    (xSize : ∀ i, v.WittSizeLE K n c₂ (ξ i))
    (light : v.HasSmallTerms K p t
      (.Iic ((B * ((∑ i, t i) - γ) + γ + 2 * δ * Fintype.card ι * B * J) * P))
      r (frameExpansion 0 Y Q)) :
    v.HasOrderAt (L *ᵥ ξ) (((T.card - 1) * B + 1) * P)
      (r + (Fintype.card ι * (B * P) : ℕ) * c₁ + (Fintype.card ι * (B * P) : ℕ) * c₂) Q := by
  let a (i : ι) := if i ∈ T then γ else 0
  have le (i) : a i ≤ γ := by by_cases hi : i ∈ T <;> simp [a, hi, hγ.le]
  have lo (i j) (h : L i j ≠ 0) : t j - a j ≤ t i - a i := by
    have hle := lower i j h
    by_cases hi : i ∈ T
    · by_cases hj : j ∈ T
      · simpa [a, hi, hj] using hle
      · simpa [a, hi, hj, le_sub_iff_add_le] using gap i hi j hj
    · have pos : 0 ≤ a j := by by_cases hj : j ∈ T <;> simp [a, hj, hγ.le]
      rw [show a i = 0 by simp [a, hi], sub_zero]
      exact (sub_le_self _ pos).trans hle
  have x (i) (ne : ξ i ≠ 0) : a i ≤ 0 := by
    simp [a, show i ∉ T from fun hi ↦ ne (base i hi)]
  have degree : Q ∈ totalWeightLE p K n (Fintype.card ι * (B * P)) :=
    mem_totalWeightLE_of_multidegree_le (fun I hI i ↦ by exact_mod_cast (balanced I hI i).2)
  have bound := balanced_bound (p := p) (w := fun i ↦ t i - a i) ht balanced
  refine order_on_plane hγ le hu hw upper lo x degree bound hc₁ hc₂ uSize wSize xSize ?_
  have sum : (∑ i, (t i - a i)) = (∑ i, t i) - T.card * γ := by
    simp [Finset.sum_sub_distrib, a, Finset.sum_ite_mem]
  have one_le : 1 ≤ T.card := Finset.card_pos.2 hT
  have eq :
      (↑(B * P : ℕ) : ℝ) * ((∑ i, (t i - a i)) + 2 * δ * Fintype.card ι * J) +
          (↑(((T.card - 1) * B + 1) * P : ℕ) : ℝ) * γ =
      (B * ((∑ i, t i) - γ) + γ + 2 * δ * Fintype.card ι * B * J) * P := by
    rw [sum]
    push_cast [Nat.cast_sub one_le]
    ring
  rw [eq]
  exact light

omit [Fintype ι] [DecidableEq ι] [v.IsTrivialOn K] [Algebra K S] in
/-- To recover an individual entry of a graph, take two constant
arguments a prescribed distance apart at which the jet does not vanish. -/
theorem integral_of_generic [Infinite K] (ne : Q ≠ 0)
    (z : (ι → WittVector p K) → ι → WittVector p S)
    (add : ∀ y y', z (y + y') = z y + z y')
    (i : ι) (h : ∀ y, WittJet.eval K _ y Q ≠ 0 → v ((z y i).coeff 0) ≤ 1)
    (u : ι → WittVector p K) : v ((z u i).coeff 0) ≤ 1 := by
  have shifted : translate n u Q ≠ 0 := by
    intro hz
    have e := congrArg (translate n (-u) (K := K)) hz
    exact ne (by simpa [WittJet.translate_translate] using e)
  obtain ⟨y, hy⟩ := exists_eval_ne_zero (p := p) (mul_ne_zero ne shifted)
  rw [map_mul, eval_translate_eq_eval_add] at hy
  have hy' := h y (left_ne_zero_of_mul hy)
  have huy := h (u + y) (right_ne_zero_of_mul hy)
  rw [add, Pi.add_apply, WittVector.add_coeff_zero] at huy
  simpa using v.map_sub_le huy hy'

end RationalFlag
#print axioms RationalFlag.balanced_bound
#print axioms RationalFlag.order_on_plane
#print axioms RationalFlag.order_at_gap
#print axioms RationalFlag.integral_of_generic
