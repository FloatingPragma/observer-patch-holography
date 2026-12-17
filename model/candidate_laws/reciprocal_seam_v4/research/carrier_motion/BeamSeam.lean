import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/- Finite identities for the signed seam response. The registered
   columns and quantum displacement hypotheses are checked separately. -/
namespace ReciprocalSeamV4.BeamSeam

/-- A common composition rule transports a displacement through any
    selected steps, provided each step is blind on its active contacts. -/
theorem propagate {X W : Type} (shift : W → X → X) (step : ℕ → X → X)
    (x y : ℕ → X) (w : ℕ → W) (n : ℕ)
    (base : y 0 = shift (w 0) (x 0))
    (off : ∀ j, x (j+1)=step j (x j))
    (onPilot : ∀ j, y (j+1)=step j (y j))
    (cov : ∀ j, j<n → ∀ a, step j (shift (w j) a) = shift (w (j+1)) (step j a)) :
    y n = shift (w n) (x n) := by
  induction n with
  | zero => exact base
  | succ k ih =>
      rw [onPilot, ih (fun j h => cov j (Nat.lt_succ_of_lt h)), cov k (Nat.lt_succ_self k), off]

/-- After three shears the top surviving response is the negative cube. -/
theorem third (a b c d : ℝ) (h0 : a=0) (h1 : b=0) (h2 : c=0) :
    2*(a-3*b+c)-(a-b)-(b-3*c+d) = -d := by linarith

/-- The change of a diagonal electric price has no dependence on the
    tip when the pilot has no component along the active shift. -/
theorem blindPrice (y J e : ℝ) (blind : e*J=0) :
    (y+J+e)^2-(y+J)^2 = 2*y*e+e^2 := by
  linarith

def first (u v : ℝ) := u+v-2
def second (v w : ℝ) := v+2*w-3
noncomputable def last (w : ℝ) := w-3/2

theorem inverse (u v w : ℝ) :
    let a:=first u v+2
    let b:=second v w+3
    let c:=last w+3/2
    a-b+2*c=u ∧ b-2*c=v ∧ c=w := by
  simp only [first,second,last]
  constructor
  · ring
  constructor <;> ring

theorem ambiguity (u v w t : ℝ) :
    first (u+t) (v-t)=first u v ∧
    second (v-t) (w+t/2)=second v w ∧
    last (w+t/2) = last w + t/2 := by
  unfold first second last
  constructor
  · ring
  constructor <;> ring

theorem resolution (u v w a b c d : ℝ)
    (h : -d ≤ first u v-first a b ∧ first u v-first a b ≤ d)
    (k : -d ≤ second v w-second b c ∧ second v w-second b c ≤ d)
    (l : -d ≤ last w-last c ∧ last w-last c ≤ d) :
    (-4*d ≤ u-a ∧ u-a ≤ 4*d) ∧ (-3*d ≤ v-b ∧ v-b ≤ 3*d) ∧
    (-d ≤ w-c ∧ w-c ≤ d) := by
  unfold first at h
  unfold second at k
  unfold last at l
  refine ⟨⟨?_,?_⟩,⟨?_,?_⟩,⟨?_,?_⟩⟩ <;> linarith

assert_no_sorry propagate
assert_no_sorry third
assert_no_sorry blindPrice
assert_no_sorry inverse
assert_no_sorry ambiguity
assert_no_sorry resolution

end ReciprocalSeamV4.BeamSeam
