import Mathlib.Data.Complex.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

/- Finite algebra used in the two proofs. The identification of the conserved
   currents, the block structure of a layer, and the spatial observables are
   proved separately in the accompanying derivation. -/
namespace ReciprocalSeam.Persistence

/-- N counts singles, Y is the common central current, T distinguishes
    spectator colour 1 from the pair. Together they determine the pair count. -/
theorem count (c₁ c₂ c₃ w : ℤ) :
    15 * (c₂+c₃) =
      2 * ((2*(c₁+c₂+c₃)-3*w) + 3*(c₁+c₂+c₃+w)) +
        5 * (-2*c₁+c₂+c₃) := by ring

/-- A block of a complex-linear map commuting with the common Z and X
    operations on one doublet is scalar. Phases multiplying X,Z cancel. -/
theorem scalar (a b c d : ℂ)
    (zb : b = -b) (zc : -c = c) (x : a = d) (u v : ℂ) :
    (a*u+b*v, c*u+d*v) = (a*u, a*v) := by
  have hb : b = 0 := by
    have h : 2*b = 0 := by rw [two_mul, ← eq_neg_iff_add_eq_zero]; exact zb
    exact (mul_eq_zero.mp h).resolve_left (by norm_num)
  have hc : c = 0 := by
    have h : 2*c = 0 := by rw [two_mul, ← eq_neg_iff_add_eq_zero]; exact zc.symm
    exact (mul_eq_zero.mp h).resolve_left (by norm_num)
  simp [hb,hc,x]

/-- One term in a measure-and-prepare relay with hidden test basis. -/
theorem relay (x z u v : ℝ) (effect : x^2+z^2 ≤ 1)
    (preparation : u^2+v^2 ≤ 1) : 1/2 + (x*u+z*v)/4 ≤ 3/4 := by
  nlinarith [sq_nonneg (x-u),sq_nonneg (z-v)]

/-- Largest squared singular value in the exponentially weighted contact. -/
theorem transfer (p l : ℝ) (hp : p ≤ 1/2)
    (quadratic : l^2 - (2 + 9*p/4)*l + 1 = 0) : l ≤ 691/250 := by
  by_contra! h
  nlinarith [mul_nonneg (sub_nonneg.mpr hp) (show 0 ≤ l by linarith),
    mul_nonneg (sub_nonneg.mpr h.le) (sub_nonneg.mpr h.le)]

/-- Iterate any bound on the weighted mean over all pairs. -/
theorem iterate (m : ℕ → ℝ) (b : ℝ) (start : m 0 ≤ b)
    (step : ∀ n, m (n+1) ≤ (691/250)^2 * m n) (n : ℕ) :
    m n ≤ ((691/250)^2)^n * b := by
  induction n with
  | zero => simpa
  | succ n ih =>
    rw [pow_succ', mul_assoc]
    exact (step n).trans (mul_le_mul_of_nonneg_left ih (sq_nonneg _))

/-- The scalar edge identity also applies to each real component of a
    complex amplitude, after the signed transport to a common chart. -/
theorem cross (a b x y : ℝ) :
    2*(a*x-b*y)*(x-y) =
      (a+b)*(x-y)^2 + (a-b)*(x^2-y^2) := by ring

/-- Apply the shifted second moment estimate at the stated shift. -/
theorem tail (p gap cost : ℝ) (g : 0 < gap) (c : 0 ≤ cost)
    (estimate : p*(gap + cost/gap)^2 ≤ cost + (cost/gap)^2) :
    p ≤ cost/(cost+gap^2) := by
  have h : 0 < cost+gap^2 := by nlinarith
  apply (le_div_iff₀ h).mpr
  have eq : (gap + cost/gap)*gap = cost+gap^2 := by
    rw [add_mul, div_mul_cancel₀ _ g.ne']; ring
  have k := mul_le_mul_of_nonneg_right estimate (sq_nonneg gap)
  rw [mul_assoc, ← mul_pow, eq, add_mul, ← mul_pow, div_mul_cancel₀ _ g.ne'] at k
  apply (mul_le_mul_iff_left₀ h).mp
  nlinarith only [k]

/-- The overlap measured one sweep apart is independent of the stopping
    count. The address, label and link comparison must be complete. -/
theorem ages {X : Type*} (compare : X → X → ℝ) (step : ℕ → X → X)
    (period : ℕ) (repeatStep : ∀ n, step (n+period) = step n)
    (preserve : ∀ n x y, compare (step n x) (step n y) = compare x y)
    (packet : ℕ → X) (advance : ∀ n, packet (n+1) = step n (packet n))
    (n : ℕ) :
    compare (packet n) (packet (n+period)) = compare (packet 0) (packet period) := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [Nat.add_right_comm n 1 period, advance, advance,
      repeatStep, preserve, ih]

end ReciprocalSeam.Persistence
