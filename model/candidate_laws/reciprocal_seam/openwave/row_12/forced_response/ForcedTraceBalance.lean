import Mathlib.Tactic.IntervalCases
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

/-!
# Trace balance of the three-plus-two response, forced by four anomaly traces

The single stock is `ℂ³ ⊕ ℂ²`. A common port response has one central direction:
a charge `a` on every colour level and a charge `b` on every weak level. The
component `Λⁱℂ³ ⊗ Λʲℂ²` of the exterior module holds `i` colour levels and `j`
weak levels and carries the charge `i a + j b`, so the vacancy is neutral and the
weak double carries the weak determinant.

A set of components is given by its membership bits: `s i` for the weak-neutral
column `j = 0`, `m i` for the doublet column `j = 1` and `t i` for the column of
the weak double `j = 2`. Only the bits of the colour triplets and antitriplets
enter the colour traces. The weak single `(0, 1)` is a member of the set.

Four traces of the set, read as left-handed matter, are assumed to vanish: the
parity of the doublet count, the mixed weak trace, the cubic colour trace and the
mixed colour trace. The conclusion is `3 a + 2 b = 0`, the trace of the response
on the five levels. No charge value enters the hypotheses.

Boundary. This is finite arithmetic on membership bits and two rationals. It
constructs no field theory, and it does not show that the registered states of a
law form a set with vanishing traces.
-/

namespace ReciprocalSeam.ForcedTraceBalance

/-- Twice the mixed weak trace of a set whose doublet column has the weak single and the
bits `m₁ m₂ m₃` at one, two and three colour levels. -/
def weakTrace (m₁ m₂ m₃ : ℕ) (a b : ℚ) : ℚ :=
  b + 3 * m₁ * (a + b) + 3 * m₂ * (2 * a + b) + m₃ * (3 * a + b)

/-- Twice the mixed colour trace: triplets at one colour level, antitriplets at two. -/
def colourTrace (s₁ s₂ m₁ m₂ t₁ t₂ : ℕ) (a b : ℚ) : ℚ :=
  s₁ * a + s₂ * (2 * a) + 2 * m₁ * (a + b) + 2 * m₂ * (2 * a + b)
    + t₁ * (a + 2 * b) + t₂ * (2 * a + 2 * b)

/-- The cubic colour trace: triplets count plus one, antitriplets minus one. -/
def colourCubic (s₁ s₂ m₁ m₂ t₁ t₂ : ℕ) : ℤ :=
  (s₁ : ℤ) - s₂ + 2 * m₁ - 2 * m₂ + t₁ - t₂

/-- The number of weak doublets, with the weak single counted. -/
def doublets (m₁ m₂ m₃ : ℕ) : ℕ := 1 + 3 * m₁ + 3 * m₂ + m₃

/-- A set of exterior components that contains the weak single has vanishing doublet parity,
mixed weak trace, cubic colour trace and mixed colour trace only on a trace-free response. -/
theorem trace_balance_forced
    (s₁ s₂ m₁ m₂ m₃ t₁ t₂ : ℕ)
    (hs₁ : s₁ ≤ 1) (hs₂ : s₂ ≤ 1) (hm₁ : m₁ ≤ 1) (hm₂ : m₂ ≤ 1) (hm₃ : m₃ ≤ 1)
    (ht₁ : t₁ ≤ 1) (ht₂ : t₂ ≤ 1) (a b : ℚ)
    (parity : doublets m₁ m₂ m₃ % 2 = 0)
    (weak : weakTrace m₁ m₂ m₃ a b = 0)
    (cubic : colourCubic s₁ s₂ m₁ m₂ t₁ t₂ = 0)
    (colour : colourTrace s₁ s₂ m₁ m₂ t₁ t₂ a b = 0) :
    3 * a + 2 * b = 0 := by
  unfold doublets at parity
  unfold weakTrace at weak
  unfold colourCubic at cubic
  unfold colourTrace at colour
  interval_cases m₁ <;> interval_cases m₂ <;> interval_cases m₃ <;>
    simp at parity <;>
    interval_cases s₁ <;> interval_cases s₂ <;> interval_cases t₁ <;> interval_cases t₂ <;>
    simp at cubic <;>
    norm_num at weak colour <;>
    linarith

/-- The response `P − 2Q` has the direction `(1/3, −1)`, which is not trace-free. -/
theorem double_weak_weight_excluded : 3 * (1 / 3 : ℚ) + 2 * (-1) ≠ 0 := by norm_num

/-- The response `P − Q + λI` has the direction `(1/3 + λ, −1/2 + λ)`, trace-free only at `λ = 0`. -/
theorem offset_excluded (l : ℚ) (h : 3 * (1 / 3 + l) + 2 * (-1 / 2 + l) = 0) : l = 0 := by
  linarith

/-- With the weak levels calibrated to `0` and `−e`, a colour level reads `−e a / (2 b)`.
On a trace-free response with charged weak levels this is `e / 3`. -/
theorem colour_reads_one_third (a b e : ℚ) (hb : b ≠ 0) (balance : 3 * a + 2 * b = 0) :
    -e * a / (2 * b) = e / 3 := by
  have ha : a = -2 * b / 3 := by linarith
  rw [ha, div_eq_div_iff (mul_ne_zero two_ne_zero hb) three_ne_zero]
  ring

end ReciprocalSeam.ForcedTraceBalance

#print axioms ReciprocalSeam.ForcedTraceBalance.trace_balance_forced
#print axioms ReciprocalSeam.ForcedTraceBalance.offset_excluded
#print axioms ReciprocalSeam.ForcedTraceBalance.colour_reads_one_third
