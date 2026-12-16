import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-! The six contractions for the Y placement on 1235 are inputs.
The table acts on the three diagonals and the doubled off-diagonals
of the symmetric curvature form in the survey frame. Physical ranges,
the geodesic expansion and the fixed-volume response are separate premises. -/

namespace ReciprocalSeam.SurveyRank

noncomputable section

structure Readings (A B C D E F u v w x y z : ℝ) : Prop where
  first : u = -2*A
  second : v = -2*A + C
  third : w = 2*A + B + C
  fourth : x = -2*A + 2*C - 2*F
  fifth : y = 2*A + B + 2*C + E + 2*F
  sixth : z = -2*A - 2*B - 2*C - 2*D - 2*E - 2*F

def traceMix (h A B C D E F : ℝ) := A + D + F - h*(B+C+E)

/-- The third reading is needed for the full inverse but drops out here. -/
def score (h u v x y z : ℝ) := (1+h)*(3*(v-u)-x-y) - z/2

variable {A B C D E F u v w x y z : ℝ}

theorem recover (r : Readings A B C D E F u v w x y z) :
    A = -u/2 ∧ B = 2*u-v+w ∧ C = v-u ∧
    D = 2*(v-u)-y-(x+z)/2 ∧ E = 2*u-3*v-w+x+y ∧ F = v-(u+x)/2 := by
  rw [r.first, r.second, r.third, r.fourth, r.fifth, r.sixth]
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_⟩ <;> ring

theorem trace_score (r : Readings A B C D E F u v w x y z) (h : ℝ) :
    traceMix h A B C D E F = score h u v x y z := by
  rw [r.first, r.second, r.fourth, r.fifth, r.sixth]
  unfold traceMix score
  ring

/-- Every old X row with the two indicated columns zero misses D.
The statement permits an arbitrary family of such rows. -/
theorem old_blind {ι : Type*} (a c e f : ι → ℝ) (h A B C D E F t : ℝ) (ht : t ≠ 0) :
    (∀ i, a i*A + 0*B + c i*C + 0*(D+t) + e i*E + f i*F =
          a i*A + 0*B + c i*C + 0*D + e i*E + f i*F) ∧
    traceMix h A B C (D+t) E F ≠ traceMix h A B C D E F := by
  constructor
  · intro i
    ring
  · unfold traceMix
    intro heq
    apply ht
    linarith only [heq]

/-- Leading coefficients only. The supplied a,b,c,d,e are the signed
squared-chord slope sums for rows one, two, four, five and six. P denotes π.
The scalar and area laws are given in cross-multiplied form. -/
theorem area_score (r : Readings A B C D E F u v w x y z)
    {h radius detG P scalar area a b c d e : ℝ}
    (hu : radius^4*u = -3*a) (hv : radius^4*v = -3*b)
    (hx : radius^4*x = -3*c) (hy : radius^4*y = -3*d)
    (hz : radius^4*z = -3*e)
    (curv : detG*scalar = 2*traceMix h A B C D E F)
    (ball : 15*area = -2*P*radius^4*scalar) :
    5*detG*area = 4*P*score h a b c d e := by
  have rescale : radius^4 * score h u v x y z = -3 * score h a b c d e := by
    calc
      _ = score h (radius^4*u) (radius^4*v) (radius^4*x)
          (radius^4*y) (radius^4*z) := by unfold score; ring
      _ = _ := by rw [hu, hv, hx, hy, hz]; unfold score; ring
  calc
    _ = detG * (15*area) / 3 := by ring
    _ = (-2*P/3) * radius^4 * (detG*scalar) := by rw [ball]; ring
    _ = (-4*P/3) * (radius^4 * score h u v x y z) := by
      rw [curv, trace_score r h]
      ring
    _ = _ := by rw [rescale]; ring

assert_no_sorry recover
assert_no_sorry trace_score
assert_no_sorry old_blind
assert_no_sorry area_score

end
end ReciprocalSeam.SurveyRank
