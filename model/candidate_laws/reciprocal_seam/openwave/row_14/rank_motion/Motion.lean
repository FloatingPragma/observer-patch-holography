import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Scalar inferences for the nine-rank motion experiment.
The contact compression, spectral inequalities and trial certificates are separate. -/
namespace ReciprocalSeam.RankMotion

/-- The charged rigid translation is untilted at a unique return reading. -/
theorem balance (b : ℝ) : (b + 3)^2 = b^2 ↔ b = -3/2 := by
  constructor <;> intro h <;> nlinarith

/-- If all excited lines lie above t, each spectral weight contributes
nonnegatively to the expectation of (H-l)(H-t). -/
theorem spectralTerm (l t x : ℝ) (hlt : l ≤ t) (hx : x = l ∨ t ≤ x) :
    0 ≤ (x - l) * (x - t) := by
  rcases hx with h | h
  · simp [h]
  exact mul_nonneg (sub_nonneg.mpr (hlt.trans h)) (sub_nonneg.mpr h)

/-- The first and second moments r,s enclose the low line l. -/
theorem enclosure (l t r s : ℝ) (hr : r < t)
    (h : 0 ≤ s - (l + t)*r + l*t) :
    r - (s - r^2)/(t - r) ≤ l := by
  rw [sub_le_comm, le_div_iff₀ (sub_pos.mpr hr)]
  nlinarith

/-- The variational bound 2K ≤ Ck² gives a rational lower certificate
for the zero-momentum curvature C at the small comparison dial. -/
theorem secant (c k gain : ℝ) (hk : 0 < k) (cap : k ≤ 2/1000)
    (hg : 0 < gain) (h : 2 * gain ≤ c*k^2) : 500000 * gain ≤ c := by
  have cp : 0 < c := by
    by_contra! hn
    nlinarith only [hg, h, mul_nonpos_of_nonpos_of_nonneg hn (sq_nonneg k)]
  have hsq : k^2 ≤ (2/1000 : ℝ)^2 := by
    nlinarith only [mul_nonneg (sub_nonneg.mpr cap) (show 0 ≤ 2/1000+k by linarith)]
  nlinarith only [h, mul_le_mul_of_nonneg_left hsq cp.le]

/-- Common nonzero momentum and action calibration cancels. -/
theorem heavier (cN cP mN mP unit : ℝ) (hn : 0 < cN) (hp : 0 < mP)
    (order : cN < cP) (n : mN*cN = unit) (p : mP*cP = unit) : mP < mN := by
  by_contra! le
  linarith only [n, p, mul_le_mul_of_nonneg_right le hn.le, mul_lt_mul_of_pos_left order hp]

/-- First two dials determine the rest price on an additive momentum shell. -/
theorem twoDials (m x y a : ℝ) (h : y < 4*x)
    (first : x*(x+2*m) = a) (second : y*(y+2*m) = 4*a) :
    m = (y^2 - 4*x^2)/(2*(4*x-y)) := by
  apply (eq_div_iff (show 2*(4*x-y) ≠ 0 by linarith)).2
  nlinarith

/-- A downward miss at the held dial rejects this shell. -/
theorem held (m x z a : ℝ) (first : x*(x+2*m) = a)
    (miss : z*(z+2*m) - 9*x*(x+2*m) < 0) : z*(z+2*m) ≠ 9*a := by
  nlinarith

/-- A charged split trial beats any prescribed relative price R once
the allowed separation n is large enough. -/
theorem split (n a fixedCost R : ℝ) (ha : 0 < a)
    (far : 9*(fixedCost-R)/a < n) :
    fixedCost + n*a*((-3/2+2)^2-(-3/2)^2)/18 < R := by
  have h := (div_lt_iff₀ ha).mp far
  nlinarith

assert_no_sorry balance
assert_no_sorry spectralTerm
assert_no_sorry enclosure
assert_no_sorry secant
assert_no_sorry heavier
assert_no_sorry twoDials
assert_no_sorry held
assert_no_sorry split

end ReciprocalSeam.RankMotion
