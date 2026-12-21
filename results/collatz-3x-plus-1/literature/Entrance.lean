import Std

/- Integer lemmas for the first entrance into the odd representative interval.
   This file uses Lean 4.36.0 and its standard library.
   It does not formalize estimates on probability distributions. -/
namespace PositiveSyracuse

def step (x : Nat) : Nat :=
  if x % 2 = 0 then x / 2 else (3 * x + 1) / 2

def state (x : Nat) : Nat → Nat
  | 0 => x
  | i + 1 => step (state x i)

def count (x : Nat) : Nat → Nat
  | 0 => 0
  | i + 1 => count x i + state x i % 2

theorem step_lt (x m : Nat) :
    step x < 3 ^ (x % 2) * m ↔ x < 2 * m := by
  unfold step
  split
  · rename_i he
    rw [he, Nat.pow_zero, Nat.one_mul]
    omega
  · rename_i ho
    have h : x % 2 = 1 := by omega
    rw [h, Nat.pow_one]
    omega

theorem state_lt (x i m : Nat) :
    state x i < 3 ^ (count x i) * m ↔ x < 2 ^ i * m := by
  induction i generalizing m with
  | zero => simp [state, count]
  | succ i ih =>
    rw [state, count, Nat.pow_add, Nat.mul_comm (3 ^ count x i),
        Nat.mul_assoc, step_lt, Nat.mul_left_comm 2, ih,
        Nat.pow_succ, Nat.mul_assoc]

theorem count_mono {x i j : Nat} (h : i ≤ j) :
    count x i ≤ count x j := by
  induction j with
  | zero =>
    have : i = 0 := by omega
    subst i
    exact Nat.le_refl _
  | succ j ih =>
    by_cases hi : i = j+1
    · exact hi ▸ Nat.le_refl _
    · have hj := ih (by omega)
      change count x i ≤ count x j + state x j % 2
      omega

theorem count_at_odd {x d : Nat} (ho : state x d % 2 = 1) (k : Nat) :
    count x k ≤ count x d ↔ k ≤ d := by
  constructor
  · intro h
    apply Classical.byContradiction
    intro hn
    have ht : d + 1 ≤ k := by omega
    have hh := count_mono (x := x) ht
    rw [count, ho] at hh
    omega
  · exact count_mono

theorem in_octave_iff {x k d : Nat} (lo : 2^k ≤ x) (hi : x < 2^(k+1)) :
    x < 2^d * 2 ↔ k ≤ d := by
  rw [← Nat.pow_succ]
  constructor
  · intro h
    exact Nat.lt_succ_iff.mp ((Nat.pow_lt_pow_iff_right (a := 2) (by decide)).mp
          (Nat.lt_of_le_of_lt lo h))
  · intro h
    exact Nat.lt_of_lt_of_le hi (Nat.pow_le_pow_right (by decide) (Nat.succ_le_succ h))

/-- At an odd endpoint with odd-step count n, membership in the first
    representative interval is equivalent to J_k ≤ n. -/
theorem first_entrance {x k n d : Nat} (lo : 2^k ≤ x) (hi : x < 2^(k+1))
    (hc : count x d = n) (ho : state x d % 2 = 1) :
    state x d < 2 * 3^n ↔ count x k ≤ n := by
  subst n
  rw [Nat.mul_comm 2, state_lt, in_octave_iff lo hi, count_at_odd ho]

theorem terminal_interval {x k : Nat} (lo : 2^k ≤ x) (hi : x < 2^(k+1)) :
    3^(count x k) ≤ state x k ∧ state x k < 2 * 3^(count x k) := by
  have lower := state_lt x k 1
  simp only [Nat.mul_one] at lower
  have upper := state_lt x k 2
  rw [← Nat.pow_succ, Nat.mul_comm _ 2] at upper
  omega

/-- The preceding odd state lies outside its interval exactly when g > q. -/
theorem last_gap {n q g z y : Nat} (lo : 3^(n+1) ≤ 2^q*z)
    (hi : 2^q*z < 2 * 3^(n+1)) (hstep : 3*y+1=2^g*z) :
    2*3^n ≤ y ↔ q < g := by
  rw [Nat.pow_succ] at lo hi
  constructor
  · intro h
    apply Classical.byContradiction
    intro hn
    have h' := Nat.mul_le_mul_right z
      (Nat.pow_le_pow_right (n := 2) (by decide) (show g ≤ q by omega))
    omega
  · intro h
    have h' := Nat.mul_le_mul_right z
      (Nat.pow_le_pow_right (n := 2) (by decide) (show q+1 ≤ g from h))
    rw [Nat.pow_succ, Nat.mul_comm _ 2, Nat.mul_assoc] at h'
    omega

/-- At the lower boundary 3^(n+1) there is no admissible inverse step. -/
theorem no_step_at_boundary {n q g z y : Nat} (h : 2^q*z = 3^(n+1))
    (hs : 3*y+1=2^g*z) : False := by
  have hd : 3 ∣ 2^q*z := by
    rw [h, Nat.pow_succ, Nat.mul_comm]
    exact Nat.dvd_mul_right 3 _
  have hz : 3 ∣ z :=
    (Nat.Coprime.pow_left q (show Nat.Coprime 2 3 by decide)).symm.dvd_of_dvd_mul_left hd
  have hy : 3 ∣ 3*y+1 := hs.symm ▸ Nat.dvd_mul_left_of_dvd hz _
  omega

theorem shift_last_gap (q g z y : Nat) :
    3*y+1 = 2^(g+q)*z ↔ 3*y+1 = 2^g*(2^q*z) := by
  rw [Nat.pow_add, Nat.mul_assoc]

/-- Exact shift of the final gap, with the earlier forward gaps held fixed. -/
theorem shifted_entrance {n q g z y : Nat} (lo : 3^(n+1) ≤ 2^q*z)
    (hi : 2^q*z < 2*3^(n+1)) :
    (3*y+1=2^g*z ∧ 2*3^n ≤ y) ↔
    (∃ r : Nat, 0 < r ∧ g=r+q ∧ 3*y+1=2^r*(2^q*z)) := by
  constructor
  · rintro ⟨hs,hy⟩
    have hq := (last_gap lo hi hs).mp hy
    have he : g = (g-q)+q := by omega
    refine ⟨g-q, by omega, he, (shift_last_gap q (g-q) z y).mp ?_⟩
    rw [← he]
    exact hs
  · rintro ⟨r,hr,rfl,he⟩
    have hs := (shift_last_gap q r z y).mpr he
    exact ⟨hs, (last_gap lo hi hs).mpr (by omega)⟩

theorem scale_unique {n q r z : Nat} (lq : 3^n ≤ 2^q*z)
    (hq : 2^q*z < 2*3^n) (lr : 3^n ≤ 2^r*z)
    (hr : 2^r*z < 2*3^n) : q=r := by
  have half : ∀ i j : Nat, 3^n ≤ 2^i*z → 2^j*z < 2*3^n → j ≤ i := by
    intro i j li hj
    by_cases h : j ≤ i
    · exact h
    · have hh := Nat.mul_le_mul_right z
        (Nat.pow_le_pow_right (n := 2) (by decide) (show i+1 ≤ j by omega))
      rw [Nat.pow_succ, Nat.mul_comm _ 2, Nat.mul_assoc] at hh
      omega
  exact Nat.le_antisymm (half r q lr hq) (half q r lq hr)

theorem zero_level {z : Nat} (ho : z % 2 = 1) (hi : z < 2*3^0) :
    z = 1 ∧ state z 0 = 1 ∧ count z 0 = 0 := by
  change z < 2 at hi
  have hz : z = 1 := by omega
  exact ⟨hz, hz, rfl⟩

#print axioms shifted_entrance
#print axioms scale_unique
#print axioms zero_level
#print axioms first_entrance
#print axioms terminal_interval
#print axioms last_gap
#print axioms no_step_at_boundary
#print axioms shift_last_gap
end PositiveSyracuse
