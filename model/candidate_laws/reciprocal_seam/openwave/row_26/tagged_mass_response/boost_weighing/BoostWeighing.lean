import Mathlib.Algebra.BigOperators.Fin
import Mathlib.Analysis.Complex.Trigonometric
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Conditional readout for a stationary, possibly stressed, world tube.
E, J, P integrate T^{00}, T^{0i}=T^{i0}, T^{ii} on its rest slice.
The reader uses the boosted simultaneous section with volume factor 1/g.
The physical frame, cut, energy and momentum identifications are inputs. -/

namespace ReciprocalSeam.BoostWeighing

noncomputable section

/-- The 0i entry of L T Lᵀ with longitudinal block L = [[g,-s],[-s,g]].
For rapidity η take g = cosh η and s = sinh η. -/
def mixed (g s E J P : ℝ) : ℝ :=
  (g * E - s * J) * (-s) + (g * J - s * P) * g

/-- The factor 1/g converts the stationary rest integral to the moving cut.
Both instruments orient their longitudinal axes the same way. -/
def pointer (c g s E J P z : ℝ) : ℝ :=
  mixed g s E J P / (c * g) + z

def odd (c g s E J P z : ℝ) : ℝ :=
  pointer c g (-s) E J P z - pointer c g s E J P z

theorem difference (c g s E J P z : ℝ) (hc : c ≠ 0) (hg : g ≠ 0) :
    odd c g s E J P z = 2 * s * (E + P) / c := by
  unfold odd pointer mixed
  field_simp
  ring

def weight (c g s E J P z : ℝ) : ℝ := c * odd c g s E J P z / (2 * s)

theorem read_axis (c g s E J P z : ℝ) (hc : c ≠ 0) (hg : g ≠ 0) (hs : s ≠ 0) :
    weight c g s E J P z = E + P := by
  unfold weight
  rw [difference c g s E J P z hc hg]
  field_simp

/-- A held boost tests the scaling even for nonzero integrated pressure. -/
theorem double_rapidity (c η E J P z z' : ℝ) (hc : c ≠ 0) :
    odd c (Real.cosh (2 * η)) (Real.sinh (2 * η)) E J P z' =
      2 * Real.cosh η * odd c (Real.cosh η) (Real.sinh η) E J P z := by
  rw [difference _ _ _ _ _ _ _ hc (Real.cosh_pos _).ne',
      difference c (Real.cosh η) _ _ _ _ _ hc (Real.cosh_pos _).ne',
      Real.sinh_two_mul]
  ring

/-- Three calibrated orthogonal comparisons yield the static source
combination. The separate energy measurement fixes the remaining offset. -/
theorem static_source (c g s E : ℝ) (J P z : Fin 3 → ℝ)
    (hc : c ≠ 0) (hg : g ≠ 0) (hs : s ≠ 0) :
    (∑ i, weight c g s E (J i) (P i) (z i)) - 2 * E = E + ∑ i, P i := by
  simp [read_axis _ _ _ _ _ _ _ hc hg hs, Fin.sum_univ_succ]
  ring

/-- Both signed readings on every axis can coincide even when the static
source differs. Shift E by a and each diagonal stress by -a. -/
theorem ambiguity (c g s E J P z a : ℝ) :
    pointer c g s (E + a) J (P - a) z = pointer c g s E J P z := by
  have h : mixed g s (E + a) J (P - a) = mixed g s E J P := by
    unfold mixed
    ring
  rw [pointer, h, pointer]

/-- Errors here include frame and simultaneous-cut uncertainties, calibrated
in common energy units. The E error enters twice. -/
theorem error_bound (wx wy wz E measured px py pz ex ey ez e : ℝ)
    (hx : |wx - (E + px)| ≤ ex) (hy : |wy - (E + py)| ≤ ey)
    (hz : |wz - (E + pz)| ≤ ez) (he : |measured - E| ≤ e) :
    |wx + wy + wz - 2 * measured - (E + px + py + pz)| ≤ ex + ey + ez + 2 * e := by
  rw [abs_le] at hx hy hz he ⊢
  constructor <;> linarith

end

assert_no_sorry difference
assert_no_sorry read_axis
assert_no_sorry double_rapidity
assert_no_sorry static_source
assert_no_sorry ambiguity
assert_no_sorry error_bound

end ReciprocalSeam.BoostWeighing
