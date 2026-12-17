import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Two positive-frequency components on a held wheel. -/
namespace ReciprocalSeamV4.SkyModes

theorem projector (k : ℝ)
    (spec : (k-5)*((k-5)^2-7)*(k-7)*(k-8)=0) :
    (k-5)*(-((k-5)^2-7)*(k-7)*(k-8)/42)=0 := by
  linear_combination -spec/42

theorem normalized : -(((5:ℝ)-5)^2-7)*(5-7)*(5-8)/42=1 := by norm_num

theorem timeWedge (a b u v k : ℝ) :
    b*(k*u-v) - (k*b-a)*u = a*u - b*v := by ring

theorem step (a b c k : ℝ) (next : c=k*b-a) :
    c^2-(k*c-b)*b = b^2-c*a := by
  linear_combination c*next

theorem twoSpokes (a b x y z : ℝ) (wronskian : y^2-x*z=1) :
    ((a*y/2+b*x)/27)*((-a*z/2+b*y/2)/27) -
      ((-a*y/2+b*x/2)/27)*((a*z/2+b*y)/27) = a*b/972 := by
  linear_combination a*b/972*wronskian

theorem current (u v un vn k : ℝ) :
    -(u+v)*(2*un-k*u-2*vn+k*v)/20 =
    (u*vn-v*un)/10 + (v*(2*vn-k*v)-u*(2*un-k*u))/20 := by ring

theorem mean : (0+0+0+(6:ℝ)*9*(1/108)/10)/4=1/80 := by norm_num

theorem rotated (a f d c s : ℝ) :
    (a*(f+c))*0-(a*s)*(a*d) = a^2*s*(-d) := by ring

assert_no_sorry projector
assert_no_sorry normalized
assert_no_sorry timeWedge
assert_no_sorry step
assert_no_sorry twoSpokes
assert_no_sorry current
assert_no_sorry mean
assert_no_sorry rotated

end ReciprocalSeamV4.SkyModes
