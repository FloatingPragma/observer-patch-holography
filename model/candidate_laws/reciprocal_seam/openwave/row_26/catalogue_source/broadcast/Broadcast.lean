import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-! The first exterior response to a two-order circulation.
The spatial coefficient and the arm contrast are independent inputs. -/
namespace ReciprocalSeam.CatalogueSource.Broadcast
set_option autoImplicit false

noncomputable def avg (v a b : ℝ) : ℝ := ((1+v)*a+(1-v)*b)/2

theorem readout (x y b r : ℝ) :
    avg x (r+b) (r-b) - avg y (r+b) (r-b) = (x-y)*b ∧
    avg x (r-b) (r+b) - avg y (r-b) (r+b) = -(x-y)*b ∧
    avg x r r - avg y r r = 0 := by
  unfold avg
  refine ⟨?_,?_,?_⟩ <;> ring

theorem distinguish (x y b : ℝ) (loss : x < y) (outside : b < 0) :
    0 < (x-y)*b := by
  exact mul_pos_of_neg_of_neg (sub_neg.mpr loss) outside

theorem even (x b : ℝ) : avg x (b^2) ((-b)^2) = b^2 := by
  unfold avg
  ring

theorem centred (c b : ℝ) :
    avg c (b^2) ((-b)^2) - (avg c b (-b))^2 = b^2 * (1-c^2) := by
  unfold avg
  ring

theorem bias (c r : ℝ) :
    avg c r (-r) = c*r ∧ avg c (-r) r = -(c*r) := by
  unfold avg
  constructor <;> ring

assert_no_sorry bias
assert_no_sorry centred
assert_no_sorry readout
assert_no_sorry distinguish
assert_no_sorry even
end ReciprocalSeam.CatalogueSource.Broadcast
