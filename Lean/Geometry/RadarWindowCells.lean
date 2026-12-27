import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Data.Real.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-!
# Radar windows: finite identities for counted cells

**What is read.** An observer sends signals in a window `[u, v]` of its clock and receives the
returns in a window `[w, z]` with `u < v ≤ w < z`. It counts the events of the cell between the
two windows, and it counts angular bins shell by shell.

**What is assumed.** For `empty_cell_obstruction`: the count of a diamond between an emission
at `s` and a return at `t` is `density * (t - s)^4` with one positive constant `density`. The
link from window counts to curvature, to a clock and to a density of events is a physical
hypothesis outside this module.

**What follows.** The mixed quartic of two separated windows is positive (`mixed_quartic_pos`),
so the counted cell is nonzero for every ordered retiming of the windows
(`empty_cell_obstruction`). The bin count of the angular shell convention is the quartic
`(5 n^4 + n^2)/6` (`angular_quartic`). Two prefix lengths are nonnegative exactly when their
difference lies in the cone of their sum (`page_cone`), and three links of at least one unit
each separate their ends by more than two units (`retiming_witness`).
-/

set_option autoImplicit false

namespace OPH.RadarWindowCells

/-- For window lengths `a > 0`, `c > 0` and a gap `b ≥ 0`, the mixed quartic
`(a+b+c)^4 - (b+c)^4 - (a+b)^4 + b^4` is positive. -/
theorem mixed_quartic_pos (a b c : ℝ) (ha : 0 < a) (hb : 0 ≤ b) (hc : 0 < c) :
    0 < (a+b+c)^4 - (b+c)^4 - (a+b)^4 + b^4 := by
  have h : (a+b+c)^4 - (b+c)^4 - (a+b)^4 + b^4 =
      2*a*c*(2*a^2 + 6*a*b + 3*a*c + 6*b^2 + 6*b*c + 2*c^2) := by ring
  rw [h]
  positivity

/-- With a positive constant density and windows `u < v ≤ w < z`, the cell count
`density * ((z-u)^4 - (z-v)^4 - (w-u)^4 + (w-v)^4)` is nonzero. -/
theorem empty_cell_obstruction (u v w z density : ℝ)
    (huv : u < v) (hvw : v ≤ w) (hwz : w < z) (hρ : 0 < density) :
    density*(z-u)^4 - density*(z-v)^4 - density*(w-u)^4 + density*(w-v)^4 ≠ 0 := by
  have h := mixed_quartic_pos (v-u) (w-v) (z-w) (sub_pos.mpr huv)
    (sub_nonneg.mpr hvw) (sub_pos.mpr hwz)
  have h' : 0 < density * (((v-u)+(w-v)+(z-w))^4 -
      ((w-v)+(z-w))^4 - ((v-u)+(w-v))^4 + (w-v)^4) := mul_pos hρ h
  apply ne_of_gt
  convert h' using 1
  ring

/-- The identity `(P - M)^2 + 4 P M = (P + M)^2` between the difference and the sum of two
strip counts. -/
theorem strip_fringe_numerators (P M : ℝ) :
    (P-M)^2 + 4*P*M = (P+M)^2 := by ring

open Finset

/-- The number of angular bins for `n` central bins when the shell `m = i + 1` holds
`10 m^2 + 2` bins and occurs `n - m` times. -/
def angularBins (n : ℕ) : ℝ :=
  (n : ℝ) + ∑ i ∈ range n, ((n : ℝ) - ((i : ℝ)+1)) * (10*((i : ℝ)+1)^2 + 2)

/-- The sum of the shell sizes `10 m^2 + 2` over the shells `m = 1` to `n`. -/
private def shells (n : ℕ) : ℝ :=
  ∑ i ∈ range n, (10*((i : ℝ)+1)^2 + 2)

/-- The sum of the shell sizes is a cubic: `3 * shells n = 10 n^3 + 15 n^2 + 11 n`. -/
private theorem shells_cubic (n : ℕ) :
    3 * shells n = 10*(n:ℝ)^3 + 15*(n:ℝ)^2 + 11*(n:ℝ) := by
  induction n with
  | zero => simp [shells]
  | succ n ih =>
    simp only [shells, sum_range_succ, Nat.cast_succ] at *
    linarith only [ih]

/-- One more central bin adds one bin and the shells counted before:
`angularBins (n + 1) = angularBins n + 1 + shells n`. -/
private theorem angular_step (n : ℕ) :
    angularBins (n+1) = angularBins n + 1 + shells n := by
  simp only [angularBins, shells, sum_range_succ, Nat.cast_succ]
  simp only [sub_self, zero_mul, add_zero]
  have h (i : ℕ) : ((n:ℝ)+1-((i:ℝ)+1)) * (10*((i:ℝ)+1)^2 + 2) =
      ((n:ℝ)-((i:ℝ)+1)) * (10*((i:ℝ)+1)^2 + 2) + (10*((i:ℝ)+1)^2 + 2) := by ring
  simp_rw [h]
  rw [sum_add_distrib]
  ring

/-- The bin count of the angular shell convention: `6 * angularBins n = 5 n^4 + n^2`. -/
theorem angular_quartic (n : ℕ) :
    6 * angularBins n = 5*(n:ℝ)^4 + (n:ℝ)^2 := by
  induction n with
  | zero => simp [angularBins]
  | succ n ih =>
    rw [angular_step, Nat.cast_succ]
    linarith only [ih, shells_cubic n]

/-- Two real prefix lengths `u`, `v` are both nonnegative exactly when `|u - v| ≤ u + v`. -/
theorem page_cone (u v : ℝ) : (0 ≤ u ∧ 0 ≤ v) ↔ |u-v| ≤ u+v := by
  rw [abs_le]; constructor <;> rintro ⟨h,k⟩ <;> constructor <;> linarith

/-- Four ordered readings with `a ≤ b` and three links of at least one unit each satisfy
`2 < e - a`. -/
theorem retiming_witness (a b c d e : ℝ) (h : a ≤ b)
    (h₁ : b+1 ≤ c) (h₂ : c+1 ≤ d) (h₃ : d+1 ≤ e) :
    2 < e-a := by linarith

#print axioms mixed_quartic_pos
#print axioms empty_cell_obstruction
#print axioms strip_fringe_numerators
#print axioms angular_quartic
#print axioms page_cone
#print axioms retiming_witness

end OPH.RadarWindowCells
