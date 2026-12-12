import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Positivity.Basic
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Local CD(0,4) on triangular links. Translate f at the center to zero.
All quantities below use a generator with total outgoing rate six. -/
set_option autoImplicit false
namespace MeshCD

/-- One contribution to half LΓ minus Γ(f,Lf), before summing the rates. -/
theorem shift (u z : ℝ) :
    (z-u)^2/4 - u*(z-u)/2 = (z-2*u)^2/4 - u^2/4 := by ring

/-- Eliminate the shared outer point of an adjacent pair of link sites.
The omitted square is nonnegative with equality at the weighted mean. -/
theorem outer {b c : ℝ} (hb : 0 < b) (hc : 0 < c) (x y z : ℝ) :
    (b*(z-2*x)^2+c*(z-2*y)^2)/4 =
    b*c/(b+c)*(x-y)^2+(b+c)/4*(z-2*(b*x+c*y)/(b+c))^2 := by
  have hp : 0 < b+c := by positivity
  field_simp
  ring

/-- Link edge in both directions plus its minimized outer point. -/
noncomputable def edge (b c x y : ℝ) :=
  b/4*(y-2*x)^2+c/4*(x-2*y)^2+b*c/(b+c)*(x-y)^2

noncomputable def five (x y z u v : ℝ) :=
  (6/5)*((3/5)*(x+y+z+u+v)^2-2*(x^2+y^2+z^2+u^2+v^2)+
    edge 1 1 x y+edge 1 1 y z+edge 1 1 z u+edge 1 1 u v+edge 1 1 v x)

noncomputable def six (b x y z u v w : ℝ) :=
  (x+y+z+u+v+w)^2/2+(b-3)*x^2-2*(y^2+z^2+u^2+v^2+w^2)+
    edge b 1 x y+edge 1 1 y z+edge 1 1 z u+edge 1 1 u v+edge 1 1 v w+edge 1 b w x

theorem pentagon (x y z u v : ℝ) :
    five x y z u v - ((6/5)*(x+y+z+u+v))^2/4 =
      (9/25)*((x-2*y+z)^2+(y-2*z+u)^2+(z-2*u+v)^2+
               (u-2*v+x)^2+(v-2*x+y)^2) := by
  unfold five edge
  ring

theorem hexagon (x y z u v w : ℝ) :
    six 1 x y z u v w - (x+y+z+u+v+w)^2/4 =
      ((x+u-y-v)^2+(y+v-z-w)^2+(z+w-x-u)^2)/2+
        (3/4)*(x-y+z-u+v-w)^2 := by
  unfold six edge
  ring

theorem next_to_pole (x y z u v w : ℝ) :
    six (6/5) x y z u v w =
      six 1 x y z u v w+
        (4*x^2+(y-2*x)^2+(w-2*x)^2)/20+((x-y)^2+(x-w)^2)/22 := by
  unfold six edge
  ring

theorem five_bound (x y z u v : ℝ) :
    ((6/5)*(x+y+z+u+v))^2/4 ≤ five x y z u v := by
  apply sub_nonneg.mp
  rw [pentagon]
  positivity

theorem six_bound (x y z u v w : ℝ) :
    (x+y+z+u+v+w)^2/4 ≤ six 1 x y z u v w := by
  apply sub_nonneg.mp
  rw [hexagon]
  positivity

theorem adjacent_bound (x y z u v w : ℝ) :
    (x+y+z+u+v+w)^2/4 ≤ six (6/5) x y z u v w := by
  rw [next_to_pole]
  exact (six_bound x y z u v w).trans
    ((le_add_of_nonneg_right (by positivity)).trans (le_add_of_nonneg_right (by positivity)))

assert_no_sorry shift
assert_no_sorry outer
assert_no_sorry pentagon
assert_no_sorry hexagon
assert_no_sorry next_to_pole
assert_no_sorry five_bound
assert_no_sorry six_bound
assert_no_sorry adjacent_bound

end MeshCD
