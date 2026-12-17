import Mathlib.Data.Matrix.Mul
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NoncommRing
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeamV4.LightMotion
open Matrix

/-- A half turn about the viewing axis preserves the parallel part
and negates the perpendicular part of a generator. -/
theorem axis {R : Type*} [Ring R] (parallel transverse : R) :
    (parallel + transverse) + (parallel - transverse) = 2 * parallel := by
  noncomm_ring

/-- Twice the quadratic coefficient of exp(tA) exp(2tB) exp(tA)
is the same as for exp(2t(A+B)). No commutativity of A and B. -/
theorem symmetricBlock {R : Type*} [Ring R] (A B : R) :
    A^2 + (2*B)^2 + A^2 + 2*(A*(2*B) + A*A + (2*B)*A) =
      (2*(A+B))^2 := by
  noncomm_ring

/-- In an oriented transverse frame the three traces recover the
two components of the circular matrix element. -/
theorem circular (xx xy yx yy zz : ℝ) :
    let t := (xx + yy + zz)/3
    let p := (xy - yx + zz)/3
    let m := (yx - xy + zz)/3
    3/4*(2*t-p-m) = (xx+yy)/2 ∧ 3/4*(m-p) = (yx-xy)/2 := by
  dsimp
  constructor <;> ring

/-- Multiplying the common field phasor by c ± i s on the two
arms. The contrast is i times the sum scaled by the signed colour
and the tangent, without needing the phase of the field phasor. -/
theorem contrast (u v c s t f : ℝ) (h : s = t*c) :
    f*((u*c-v*s)-(u*c+v*s)) = -t*f*((v*c+u*s)+(v*c-u*s)) ∧
    f*((v*c+u*s)-(v*c-u*s)) = t*f*((u*c-v*s)+(u*c+v*s)) := by
  rw [h]
  constructor <;> ring

/-- Summing over a branch and its separated children does not
change a prefix mark, even for signed terminal weights. -/
theorem prefixWeight {R : Type*} [Ring R] (f u v w : R) :
    f*u + f*v + f*w = f*(u+v+w) := by
  rw [mul_add, mul_add]

/-- Any common left inverse decodes both the arrival frequencies and
each quadrature independently. -/
theorem recover {I J R : Type*} [Fintype I] [Fintype J] [DecidableEq I]
    [Ring R] (L : Matrix I J R) (A : Matrix J I R)
    (h : L * A = 1) (x : I → R) : L.mulVec (A.mulVec x) = x := by
  rw [mulVec_mulVec, h, one_mulVec]

/-- The inversion test also works with a residual smaller than one.
Apply to the largest coordinate of the difference of two solutions. -/
theorem unique (d r : ℝ) (hd : 0 ≤ d) (hr : r < 1) (h : d ≤ r*d) : d = 0 := by
  by_contra bad
  have hp : 0 < d := lt_of_le_of_ne hd (Ne.symm bad)
  have w := mul_lt_mul_of_pos_right hr hp
  linarith

/-- An isolated visit to a fresh endpoint recovers the outgoing
weight from the two marginals. -/
theorem arrival (p f : ℝ) :
    p-(p-f) = f ∧ (p-f)+f=p := by constructor <;> ring

/-- The centroid change for this crossing is its weight times
the measured displacement, component by component. -/
theorem centroid (p f x y z : ℝ) :
    ((p-f)*x + f*y + z) - (p*x + z) = f*(y-x) := by ring

/-- Common Gram in the three material arms. -/
noncomputable def square (g x y z : ℝ) :=
  x^2 + y^2 + z^2 + 2*g*(x*y+x*z+y*z)

/-- The observed change of arm basis is a full isometry, including
translations of the origin and all differences used for velocity. -/
theorem frame (g x y z u v w : ℝ) :
    square g (-x - -u) (-z - -w) (-y - -v) =
      square g (x-u) (y-v) (z-w) := by
  unfold square
  ring

theorem speed (g x y z a b : ℝ) :
    b^2 * square g (-x*a) (-z*a) (-y*a) =
    a^2 * square g (x*b) (y*b) (z*b) := by
  unfold square
  ring

/-- One inverse recovers every joint record column. -/
theorem joint {I J B R : Type*} [Fintype I] [Fintype J] [DecidableEq I]
    [Ring R] (L : Matrix I J R) (A : Matrix J I R) (X : Matrix I B R)
    (h : L * A = 1) : L * (A * X) = X := by
  rw [← Matrix.mul_assoc, h, Matrix.one_mul]

/-- For any payoff on one cohort, evaluate its mean after decoding.
This includes products of two payoffs on the same joint record. -/
theorem payoff {I J B : Type*} [Fintype I] [Fintype J] [Fintype B]
    [DecidableEq I] (L : Matrix I J ℝ) (A : Matrix J I ℝ) (X : Matrix I B ℝ)
    (h : L * A = 1) (f : I → B → ℝ) :
    (∑ i, ∑ b, f i b * (L * (A * X)) i b) =
    ∑ i, ∑ b, f i b * X i b := by
  rw [joint L A X h]

/-- A conditionally constant electric sign has zero cross contrast. -/
theorem independent (p q t : ℝ) : (p*t)*q - (q*t)*p = 0 := by ring

assert_no_sorry joint
assert_no_sorry payoff
assert_no_sorry independent
assert_no_sorry frame
assert_no_sorry speed
assert_no_sorry axis
assert_no_sorry symmetricBlock
assert_no_sorry circular
assert_no_sorry contrast
assert_no_sorry prefixWeight
assert_no_sorry recover
assert_no_sorry unique
assert_no_sorry arrival
assert_no_sorry centroid

end ReciprocalSeamV4.LightMotion
