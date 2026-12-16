import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Two terminal comparisons on a coherent four-word input.
The identities are homogeneous. Sum over real and imaginary components
and over preparations with their probabilities. The contact matrices,
outcome calibration and register factorization are inputs. -/

namespace ReciprocalSeam.QEdge

/-- One Cartesian component of the two surviving amplitudes on the
middle visit. Absorb the two known stay phases in b and c.
The hop flags separately give (1-r²)|b|² and (1-t²)|c|². -/
theorem ordinary (a b c d r t : ℝ) :
    let m := a^2+b^2+c^2+d^2
    let z := ((a-d)^2+(r*b+t*c)^2)/2
    let s := ((a+d)^2+(r*b-t*c)^2)/2
    z + s + (1-r^2)*b^2 + (1-t^2)*c^2 = m ∧
      (m-z+s-(1-r*t)*(b^2+c^2))/2 =
        (a+d)^2/2 + r*t*((b-c)^2/2) := by
  dsimp
  constructor <;> ring

/-- A small deficit controls both wrong sectors when both stays occur. -/
theorem budget (x y z ε : ℝ) (hx : 0 ≤ x) (hy : 0 ≤ y) (hz : 0 < z)
    (hle : z ≤ 1) (obs : x + z*y ≤ ε) :
    x ≤ ε ∧ x+y ≤ ε/z := by
  constructor
  · linarith only [obs, mul_nonneg hz.le hy]
  · apply (le_div_iff₀ hz).mpr
    linarith only [obs, mul_le_of_le_one_left hx hle]

/-- No intervening BC visit. The two other words have no path to Q=0. -/
theorem isolated (a b c d e f : ℝ) :
    let m := a^2+b^2+c^2+d^2+e^2+f^2
    m - ((a-d)^2+(b+c)^2)/2 = (a+d)^2/2 + (b-c)^2/2 + e^2+f^2 := by
  dsimp
  ring

theorem isolated_exact (a b c d e f : ℝ) :
    a^2+b^2+c^2+d^2+e^2+f^2 = ((a-d)^2+(b+c)^2)/2 ↔
      d = -a ∧ c = b ∧ e = 0 ∧ f = 0 := by
  constructor
  · intro h
    have q := isolated a b c d e f
    dsimp at q
    rw [h, sub_self] at q
    have h₁ := sq_nonneg (a+d)
    have h₂ := sq_nonneg (b-c)
    have h₃ := sq_nonneg e
    have h₄ := sq_nonneg f
    have zero (x : ℝ) (hh : x^2 ≤ 0) : x = 0 := sq_eq_zero_iff.mp (le_antisymm hh (sq_nonneg x))
    have ad := zero (a+d) (by linarith)
    have bc := zero (b-c) (by linarith)
    exact ⟨by linarith, by linarith, zero e (by linarith), zero f (by linarith)⟩
  · rintro ⟨rfl,rfl,rfl,rfl⟩
    ring

/-- The release maps the two input components into the indicated plane.
Here b is measured after removing the common factor i on AC and BD. -/
theorem release (α β : ℝ) :
    let a := (α-β)/2
    let b := (α+β)/2
    2*a^2 + 2*b^2 = α^2+β^2 ∧
      a^2+b^2+b^2+(-a)^2 = ((a-(-a))^2+(b+b)^2)/2 := by
  dsimp
  constructor <;> ring

assert_no_sorry ordinary
assert_no_sorry budget
assert_no_sorry isolated
assert_no_sorry isolated_exact
assert_no_sorry release
end ReciprocalSeam.QEdge
