import FlagGap
import New.WittVanishing.JetElimination.Main

/-!
# Local estimates for partial sums of Witt degrees

This file checks the power bound (13) and the finite-chart estimate
in §4.2 of collective-flag-weights.md, and the last change of
variables followed by one-block elimination in §5. The hypotheses are stated in
terms of block degrees, including their weighted lower bound. The
probabilistic construction and global argument are separate.

The imports use lsernau/abc-lean at
6b1a33c1a32933e35fb9584b09ac00f74f4eea16.
-/

open WittJet WittVector MvPolynomial Valuation Real Matrix

noncomputable section
namespace RationalFlag

variable {p m : ℕ} [Fact p.Prime] {K S ι : Type} [Field K] [CommRing S] [CharP S p]
  [Algebra K S] {v : Valuation S NNReal} [v.IsTrivialOn K]
  {s : ℝ} {u : (WittVector p S)ˣ}

/-- The positive part in (13) is natural subtraction. -/
theorem power_bound (hu : v.WittSizeLE K (m + 1) s u.val) (e : ℕ) :
    v.WittSizeLE K (m + 1)
      (e * s + ((e - m : ℕ) : ℝ) * (log (v (u.val.coeff 0)) - s)) (u.val ^ e) := by
  rcases le_total e m with em | me
  · simpa [Nat.sub_eq_zero_of_le em] using hu.pow e
  · have hp := hu.zpow (e : ℤ)
    rw [zpow_natCast, Units.val_pow_eq_pow_val, Int.cast_natCast] at hp
    exact hp.mono (le_of_eq (by rw [Nat.cast_sub me]; ring))

variable [Fintype ι] {Q : JetRing K ι (m+1)}
  {B E k : ℕ} {e : ι → ℕ} {G : Matrix ι ι (WittVector p S)}

/-- At either finite chart the multiplier times any coefficient is
bounded by exp(k s p^m). Constants B and E have the meanings in (10).
The row weights use the block exponent shifted down by m. -/
theorem finite_chart
    (hs : 0 ≤ s) (hu : v.WittSizeLE K (m + 1) s u.val)
    (hG : ∀ i j, v.WittSizeLE K (m + 1) s (G i j))
    (he : ∀ i, e i ≤ 2 * B)
    (total : ∀ I ∈ Q.support, ∑ i, multidegree p I i ≤ 2 * Fintype.card ι * B * p ^ m)
    (lower : ∀ I ∈ Q.support,
      E * p ^ m ≤ ∑ i, (e i - m) * multidegree p I i)
    (cost : 2 * Fintype.card ι * B * (2 * B + 1) ≤ k)
    (I) :
    ghostComponent m (u ^ (-(E : ℤ))).val *
      (frameExpansion 0 (Matrix.of fun i j ↦ u.val ^ e i * G i j) Q).coeff I ∈
        v.ball K (k * s * p ^ m) := by
  let L := log (v (u.val.coeff 0))
  let w (i : ι) := (2 * B + 1 : ℝ) * s + ((e i - m : ℕ) : ℝ) * (L - s)
  have size (i j : ι) : v.WittSizeLE K (m + 1) (w i + (0 : ℝ)) (u.val ^ e i * G i j) := by
    refine WittSizeLE.mono ((power_bound hu (e i)).mul (hG i j)) ?_
    have hi : (e i : ℝ) ≤ 2 * B := by exact_mod_cast he i
    dsimp [w, L]
    linarith only [mul_le_mul_of_nonneg_right hi hs]
  have hL : L ≤ s := hu.log_le hs
  have weighted : Q ∈ weightLE K (coordWeight p (m+1) w)
      (k * s * p ^ m + E * L * p ^ m) := by
    refine mem_weightLE.2 fun J hJ ↦ ?_
    rw [weight_eq_sum_multidegree_smul]
    have ht : (∑ i, (multidegree p J i : ℝ)) ≤ 2 * Fintype.card ι * B * (p : ℝ) ^ m := by
      exact_mod_cast total J hJ
    have hl : E * (p : ℝ) ^ m ≤
        ∑ i, ((e i - m : ℕ) : ℝ) * (multidegree p J i : ℝ) := by
      exact_mod_cast lower J hJ
    have hc : (2 : ℝ) * Fintype.card ι * B * (2 * B + 1 : ℝ) ≤ k := by
      exact_mod_cast cost
    have h1 := mul_le_mul_of_nonneg_right ht (show 0 ≤ (2 * B + 1 : ℝ) * s by positivity)
    have h2 := mul_le_mul_of_nonpos_right hl (sub_nonpos.mpr hL)
    have h3 := mul_le_mul_of_nonneg_right hc (show 0 ≤ s * (p : ℝ) ^ m by positivity)
    have h4 : 0 ≤ E * s * (p : ℝ) ^ m := by positivity
    calc
      _ = (∑ i, (multidegree p J i : ℝ)) * ((2 * B + 1 : ℝ) * s) +
          (∑ i, ((e i - m : ℕ) : ℝ) * (multidegree p J i : ℝ)) * (L - s) := by
        rw [Finset.sum_mul, Finset.sum_mul, ← Finset.sum_add_distrib]
        refine Finset.sum_congr rfl fun i _ ↦ ?_
        dsimp [w]
        rw [nsmul_eq_mul]
        ring
      _ ≤ _ := by linarith only [h1, h2, h3, h4]
  rw [ghostComponent_zpow_mul_mem_ball_iff]
  refine ball_mono ?_ (coeff_frameExpansion_mem_ball (w' := fun _ : ι ↦ 0) weighted
    (ν := Matrix.of fun i j ↦ u.val ^ e i * G i j) size I)
  simp [weight_coordWeight_const, L, sub_eq_add_neg]


section SingleBlock
variable [CharP K p] [PerfectField K] [Infinite K]

omit [CharP S p] [Fintype ι] in
/-- A bound on the *sum* of the degrees in the blocks being moved,
followed by jet elimination with N = 16. The hypothesis 'restrict_eq'
identifies the two expansions of the given one-block restriction f.
There is no bound on the number of moved blocks in the required prime. -/
theorem integral_after_move
    {x ξ : ι → WittVector p S} {A : Matrix ι Unit (WittVector p S)}
    {f : JetRing K Unit (m+1)} {z : WittVector p S}
    {θ D R κ : ℕ} {c r : ℝ}
    (ω ω' : ι → ℕ) (split : ∀ i, 1 = ω i + ω' i)
    (width : θ + R ≤ D) (hθ : 0 < θ)
    (hκ : κ = eliminationDegree (m+1) 16) (hp : κ < p)
    (nonzero : f ≠ 0) (one_degree : f ∈ totalWeightLE p K _ (16 * θ))
    (total : Q ∈ totalWeightLE p K _ k)
    (group : Q ∈ weightLE K (coordWeight p _ ω') R)
    (hc : 0 ≤ c) (hz : v.WittSizeLE K (m+1) c z)
    (order : v.HasOrderAt x D r Q)
    (moves : ∀ i, ξ i ≠ 0 → ω i ≤ 0)
    (hs : ∀ i, v.WittSizeLE K (m+1) c (ξ i))
    (hA : ∀ i j, v.WittSizeLE K (m+1) c (A i j))
    (restrict_eq : translate (m+1) (fun _ : Unit ↦ z) f =
      frameExpansion ξ A (translate (m+1) x Q))
    (cost : r + k * c ≤ θ * (16 * c - (κ + 1) * c)) :
    v (z.coeff 0) ≤ 1 := by
  have light : v.HasSmallTerms K p ω (.Iio θ) r (translate (m+1) x Q) := by
    refine order.of_mem_weightLE (.Iio _) split (translate_mem_weightLE bot_le x group) ?_
    intro a ha
    exact lt_of_lt_of_le (Nat.add_lt_add_right ha R) width
  have pole : v.HasOrderAt (fun _ : Unit ↦ z) θ (θ * (16 * c - (κ + 1) * c)) f := by
    rw [HasOrderAt, restrict_eq]
    refine HasSmallTerms.mono (hasSmallTerms_frameExpansion light (.Iio _)
      (translate_mem_weightLE bot_le x total) hc hs hA moves ?_) cost
    intro i j _
    change ω i ≤ 1
    exact le_self_add.trans (split i).ge
  have hk : eliminationDegree (Fintype.card Unit * (m+1)) 16 = κ := by simp [hκ]
  obtain ⟨g, ng, _, bound⟩ := jet_elimination (by decide : 0 < 16) hθ nonzero
    (hk.trans_lt hp) one_degree
  rw [hk] at bound
  have scaled : aeval (fun _ : Unit ↦ z.coeff 0) g ∈ v.ball K (-c) := by
    refine ball_mono ?_ (bound S v hc (by positivity : 0 ≤ ((κ : ℝ)+1)*c)
      (fun _ ↦ hz) pole)
    linarith
  exact le_one_of_aeval_mem_ball ng (hz.coeff_zero_mem m.succ_pos) scaled

end SingleBlock
end RationalFlag

#print axioms RationalFlag.power_bound
#print axioms RationalFlag.finite_chart
#print axioms RationalFlag.integral_after_move
