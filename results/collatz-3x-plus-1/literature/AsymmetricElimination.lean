import New.WittVanishing.JetElimination.Main

/-!
# An asymmetric order allocation for Witt jets

The input is the JetElimination directory of lsernau/abc-lean at
6b1a33c1a32933e35fb9584b09ac00f74f4eea16. Only the first invocation with
the smaller order uses a ratio depending on the number of omitted
coordinates in its base. The second invocation starts with the derivative
ideal and has base N + 3.

This file checks the elimination step, independently of the lattice
estimates and the subsequent Collatz applications.
-/

open MvPolynomial Valuation WittJet

noncomputable section
namespace AsymmetricElimination

variable {p : ℕ} [Fact p.Prime] {ι K : Type} [Field K] [CharP K p]
  [PerfectField K] [Infinite K] [Finite ι] {n : ℕ}
  {Q : JetRing K ι n} {S : Set (WittIndex ι n)}

/-- Reserve N/(N+1) of the order for the last use of the determinant. -/
theorem reserve_order {γ N t : ℕ}
    (hw : Q ∈ totalWeightLE p K n γ) (hne : Q ≠ 0)
    (hN : 0 < N) (hγ : 0 < γ)
    (hp : (N * (N+1) * (t+1) + 2) ^ (t+2) < p)
    (first : firstCoords ι n ⊆ S) (low : IsLowerSet S)
    (card : Sᶜ.ncard = t+1) :
    HasEliminant (discsOfType p Q (γ, (γ:ℝ)/N)) S
      (((N:ℝ)+3) ^ (t+3)) := by
  classical
  have nonempty : Sᶜ.Nonempty := Set.nonempty_of_ncard_ne_zero (by omega)
  obtain ⟨j, hj, hjmin⟩ := Sᶜ.toFinite.exists_minimal nonempty
  have lower' : IsLowerSet (insert j S) := by
    intro b a hab hb
    rcases Set.mem_insert_iff.mp hb with rfl | inS
    · by_cases ha : a ∈ S
      · exact Set.mem_insert_of_mem _ ha
      · exact Set.mem_insert_iff.mpr (.inl (le_antisymm hab (hjmin ha hab)))
    · exact Set.mem_insert_of_mem _ (low hab inS)
  have ct : (insert j S)ᶜ.ncard = t := by
    have eq : (insert j S)ᶜ = Sᶜ \ {j} := by ext v; simp [and_comm]
    rw [eq, Set.ncard_sdiff_singleton_of_mem hj, card]
    omega
  let A := N * (N+1) * (t+1)
  have Apos : 0 < A := by unfold A; positivity
  have before := exists_eliminant_of_isLowerSet hw hne Apos hγ hp
    (first.trans (Set.subset_insert ..)) lower' ct
  have lt : ((A:ℝ)+2)^(t+2) < (p:ℝ) := by exact_mod_cast hp
  obtain ⟨G, supp, Gne, span⟩ :=
    before.exists_mem_supported_mem_span_hasseDeriv lt first hj lower'
  have iden : ((t:ℝ)+1)*(γ/A:ℝ) + (γ:ℝ)/((N+1:ℕ):ℝ) = (γ:ℝ)/N := by
    unfold A
    push_cast
    field_simp
    ring
  have good : Q ∈ smallOn (discsOfType p Q (γ, (γ:ℝ)/N)) (γ, (γ:ℝ)/N) :=
    ⟨mem_ball_weightValuation_natCast.2 hw, fun _ h ↦ h⟩
  have usable : G ∈ Ideal.span (↑(smallOn (discsOfType p Q (γ, (γ:ℝ)/N))
      (γ, (γ:ℝ)/((N+1:ℕ):ℝ))) : Set (JetRing K ι n)) := by
    refine Ideal.span_mono ?_ span
    rintro _ ⟨I, hI, rfl⟩
    exact hasseDeriv_mem_smallOn good le_rfl (by linarith)
  have final := exists_eliminant (Nat.succ_pos N) hγ low card supp Gne usable
  rw [show ((N+1:ℕ):ℝ) + 2 = (N:ℝ) + 3 by push_cast; ring] at final
  exact final

#print axioms reserve_order


/-- A single block of depth t+2. The first coordinate has norm at most one. -/
theorem one_block {t N θ : ℕ} {q : JetRing K Unit (t+2)}
    {A : Type} [CommRing A] [Algebra K A]
    {v : Valuation A NNReal} [v.IsTrivialOn K] {z : WittVector p A} {σ : ℝ}
    (hθ : 0 < θ) (hN : 0 < N)
    (hp : (N * (N+1) * (t+1) + 2) ^ (t+2) < p)
    (nonzero : q ≠ 0) (degree : q ∈ totalWeightLE p K _ (N*θ))
    (size : v.WittSizeLE K (t+2) σ z) (hs : 0 ≤ σ)
    (order : v.HasOrderAt (fun _ : Unit ↦ z) θ
       (θ * (N * σ - ((((N:ℝ)+3) ^ (t+3)) + 1) * σ)) q) :
    v (z.coeff 0) ≤ 1 := by
  classical
  let ι₀ : Unit → WittIndex Unit (t+2) := fun i ↦ ⟨i,0⟩
  have singleton : firstCoords Unit (t+2) = {ι₀ ()} := by
    ext ⟨⟨⟩, j⟩
    constructor
    · intro h
      change j.val = 0 at h
      have hz : j = 0 := Fin.ext h
      subst j
      exact Set.mem_singleton _
    · intro h
      have he : (⟨(), j⟩ : WittIndex Unit (t+2)) = ι₀ () := Set.mem_singleton_iff.mp h
      exact congrArg (fun a : WittIndex Unit (t+2) ↦ a.2.val) he
  have ct : (firstCoords Unit (t+2))ᶜ.ncard = t+1 := by
    rw [singleton, show ({ι₀ ()} : Set (WittIndex Unit (t+2)))ᶜ =
      Set.univ \ {ι₀ ()} by ext; simp]
    rw [Set.ncard_sdiff_singleton_of_mem (Set.mem_univ _)]
    simp [Nat.card_eq_fintype_card, WittIndex]
  let κ : ℝ := ((N:ℝ)+3) ^ (t+3)
  let ρ := (κ+1)*σ
  have hr : 0 ≤ ρ := by unfold ρ κ; positivity
  have aux := reserve_order degree nonzero hN (Nat.mul_pos hN hθ) hp
    (Set.Subset.refl _) isLowerSet_firstCoords ct
  have div : ((N * θ : ℕ):ℝ) / N = θ := by push_cast; field_simp
  rw [div] at aux
  obtain ⟨η, pos, f, supp, ne, valid⟩ := aux
  have van : ↑f.vars ⊆ Set.range ι₀ := by
    apply (mem_supported.mp supp).trans
    rw [singleton]
    exact Set.singleton_subset_iff.mpr ⟨(),rfl⟩
  obtain ⟨g, eq⟩ := exists_rename_eq_of_vars_subset_range f ι₀
    (by intro a b _; exact Subsingleton.elim a b) van
  have gne : g ≠ 0 := by
    intro zer
    exact ne (by rw [← eq, zer, map_zero])
  let x : Unit → WittVector p A := fun _ ↦ z
  let disc : Disc p Unit K (t+2) :=
    { v, x, σ := ⟨σ,hs⟩, ρ := ⟨ρ,hr⟩, size_le := fun _ ↦ size }
  have large : q ∈ (v.wittDiscNorm x 0).ball K ((N*θ:ℕ)*σ) :=
    mem_ball_wittDiscNorm_of_mem_totalWeightLE hs (fun _ ↦ size) hs degree
  have membership : disc ∈ discsOfType p q ((N*θ:ℕ), θ) := by
    apply HasOrderAt.mem_ball _ hr large
    exact order.mono (le_of_eq (by simp [ρ, κ]; ring))
  have test : f ∈ disc.ofType (κ*η, η) := valid.2 disc membership
  have peval : aeval (fun _ : Unit ↦ z.coeff 0) g ∈ v.ball K (-(η * σ)) := by
    have e : WittJet.eval K _ x f = aeval (fun _ : Unit ↦ z.coeff 0) g := by
      rw [← eq]
      simp [WittJet.eval, aeval_rename, x, ι₀, Function.comp_def]
    have small := mem_ball_wittDiscNorm.1 test 0
    have alg : κ * η * σ - η * ρ = -(η * σ) := by unfold ρ; ring
    rw [← alg]
    simpa [disc, coeff_translate, e] using! small
  obtain ⟨a, ha⟩ := exists_nat_ge (1/η)
  have aη : 1 ≤ (a:ℝ)*η := (div_le_iff₀ pos).mp ha
  apply le_one_of_aeval_mem_ball (pow_ne_zero a gne) (size.coeff_zero_mem (by omega))
  rw [map_pow]
  refine ball_mono ?_ (pow_mem_ball peval a)
  nlinarith [mul_le_mul_of_nonneg_right aη hs]

#print axioms one_block

end AsymmetricElimination
