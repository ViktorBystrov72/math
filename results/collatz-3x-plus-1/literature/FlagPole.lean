import FlagGap
import New.Vojta.TangentVectors.Jet.Elimination

/-!
# Integrality on the graph of a flagged plane

This file applies one-coordinate elimination from lsernau/abc-lean
6b1a33c1a32933e35fb9584b09ac00f74f4eea16 to the order bound in
FlagGap.lean. It assumes the triangular identities and size bounds,
including those for the map of constant arguments to graph points.
-/

open MvPolynomial WittJet Valuation Matrix LogTangent

noncomputable section
namespace RationalFlag

variable {p m : ℕ} [Fact p.Prime] {K S ι : Type} [Field K] [CharP K p] [IsAlgClosed K]
  [CommRing S] [Algebra K S] [Fintype ι] [DecidableEq ι]
  {v : Valuation S NNReal} [v.IsTrivialOn K] {Q : JetRing K ι (m + 1)}

local notation "φ" => WittVector.map (algebraMap K S)
local notation "E" B:max => eliminationDegree (m + 1) (Fintype.card ι * B + 1)

/-- For each transverse index, eliminate that one variable and leave
all other transverse variables free. The case of just one transverse
index uses the empty set in the elimination theorem. -/
theorem graph_integral_of_order {B : ℕ} {c : ℝ}
    (T : Finset ι) (hp : E B < p) (ne : Q ≠ 0)
    (degree : ∀ I ∈ Q.support, ∀ i, multidegree p I i ≤ B * p ^ m)
    (z : (ι → WittVector p K) → ι → WittVector p S)
    (add : ∀ y y', z (y + y') = z y + z y')
    (head : ∀ y i, i ∉ T → z y i = φ (y i))
    (hc : 0 ≤ c) (size : ∀ y i, v.WittSizeLE K (m + 1) c (z y i))
    (order : ∀ y, v.HasOrderAt (z y) (((T.card - 1) * B + 1) * p ^ m)
      (-(((E B : ℕ) + 1 : ℝ) * c) * p ^ m) Q)
    (i : ι) (hi : i ∈ T) (u : ι → WittVector p K) : v ((z u i).coeff 0) ≤ 1 := by
  refine integral_of_generic ne z add i ?_ u
  intro y hy
  obtain ⟨g, hne, -, eliminate⟩ :=
    exists_aeval_mem_ball_of_eval_ne_zero (S := S) hy (.punit i) degree (by simp) hp
  have agree (j) (hj : j ∉ T.erase i) (off : j ∉ Set.range (Function.Embedding.punit i)) :
      z y j = φ (y j) := by
    apply head
    intro mem
    exact hj (Finset.mem_erase.2 ⟨fun eq ↦ off ⟨(), eq.symm⟩, mem⟩)
  have ord : v.HasOrderAt (z y) (((T.erase i).card * B + 1) * p ^ m)
      (-(((E B : ℕ) + 1 : ℝ) * c) * p ^ m) Q := by
    rw [Finset.card_erase_of_mem hi]
    exact order y
  have small : aeval (fun _ ↦ (z y i).coeff 0) g ∈ v.ball K (-c) :=
    eliminate v _ hc (size y) agree ord
  exact le_one_of_aeval_mem_ball hne ((size y i).coeff_zero_mem m.succ_pos) small

/-- The order argument and one-coordinate elimination, with the cost
of the changes displayed as an explicit hypothesis. For an entry of
the graph use the appropriate standard unit vector as `u`. -/
theorem graph_integral_of_gap
    {Y U L W : Matrix ι ι (WittVector p S)}
    {t : ι → ℝ} {γ δ J r c₁ c₂ c : ℝ} {B : ℕ}
    (T : Finset ι) (hp : E B < p) (ne : Q ≠ 0) (hγ : 0 < γ)
    (gap : ∀ i ∈ T, ∀ j ∉ T, t j + γ ≤ t i)
    (hu : Y * U = L) (hw : L * W = 1)
    (upper : ∀ i j, U i j ≠ 0 → t i ≤ t j)
    (lower : ∀ i j, L i j ≠ 0 → t j ≤ t i)
    (ξ : (ι → WittVector p K) → ι → WittVector p S)
    (add : ∀ y y', ξ (y + y') = ξ y + ξ y')
    (base : ∀ y i, i ∈ T → ξ y i = 0)
    (head : ∀ y i, i ∉ T → (L *ᵥ ξ y) i = φ (y i))
    (ht : ∀ i, |t i - (if i ∈ T then γ else 0)| ≤ J)
    (balanced : ∀ I ∈ Q.support, ∀ i, (multidegree p I i : ℝ) ∈
      Set.Icc ((1 - 2 * δ) * (B * p ^ m : ℕ)) (↑(B * p ^ m : ℕ) : ℝ))
    (hc₁ : 0 ≤ c₁) (hc₂ : 0 ≤ c₂) (hc : 0 ≤ c)
    (uSize : ∀ i j, v.WittSizeLE K (m + 1) c₁ (U i j))
    (wSize : ∀ i j, v.WittSizeLE K (m + 1) c₂ (W i j))
    (xSize : ∀ y i, v.WittSizeLE K (m + 1) c₂ (ξ y i))
    (size : ∀ y i, v.WittSizeLE K (m + 1) c ((L *ᵥ ξ y) i))
    (light : v.HasSmallTerms K p t
      (.Iic ((B * ((∑ i, t i) - γ) + γ + 2 * δ * Fintype.card ι * B * J) * (p ^ m : ℕ)))
      r (frameExpansion 0 Y Q))
    (cost : r + (Fintype.card ι * (B * p ^ m) : ℕ) * c₁ +
        (Fintype.card ι * (B * p ^ m) : ℕ) * c₂ ≤ -(((E B : ℕ) + 1 : ℝ) * c) * p ^ m)
    (i : ι) (hi : i ∈ T) (u : ι → WittVector p K) : v (((L *ᵥ ξ u) i).coeff 0) ≤ 1 := by
  refine graph_integral_of_order T hp ne (fun I hI j ↦ ?_) (fun y ↦ L *ᵥ ξ y)
    (by simp [add, mulVec_add]) head hc size ?_ i hi u
  · exact_mod_cast (balanced I hI j).2
  intro y
  exact (order_at_gap T ⟨i, hi⟩ hγ gap hu hw upper lower (base y) ht balanced
    hc₁ hc₂ uSize wSize (xSize y) light).mono cost

end RationalFlag

#print axioms RationalFlag.graph_integral_of_order
#print axioms RationalFlag.graph_integral_of_gap
