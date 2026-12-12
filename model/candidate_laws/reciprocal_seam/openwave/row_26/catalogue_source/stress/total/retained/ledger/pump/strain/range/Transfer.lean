import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeam.Transfer
set_option autoImplicit false

/-- Five fixed abscissae distinguish a common first-order time stretch
from any cubic, including those from a general three-port perturbation.
The scale includes the nonzero common logarithm. -/
theorem noStretch (a b c d t : ℝ)
    (h₁ : a + b*(3/2) + c*(3/2)^2 + d*(3/2)^3 = t*(3375/4))
    (h₂ : a + b*(25/4) + c*(25/4)^2 + d*(25/4)^3 = t*(156065/16))
    (h₃ : a + b*(361/24) + c*(361/24)^2 + d*(361/24)^3 = t*(169591625/2304))
    (h₄ : a + b*(4225/144) + c*(4225/144)^2 + d*(4225/144)^3 =
      t*(163286391905/373248))
    (h₅ : a + b*(44521/864) + c*(44521/864)^2 + d*(44521/864)^3 =
      t*(716779060628125/322486272)) :
    t = 0 := by
  linarith only [h₁,h₂,h₃,h₄,h₅]

/-- The end to end minor after restoring a shared response. -/
theorem freeMinor (x m b v w : ℝ) :
    (x^2*m+b*v^2)*(m+b*w^2) - (x*m+b*v*w)^2 =
      b*m*(v-x*w)^2 := by ring

/-- From the row sum of the free transmission and the measured shared
response recover one component of the interior column, removing the single
side channel. The shared response sum is nonpositive. -/
theorem recover (s m r w b v total : ℝ)
    (hs : 0 < s) (hb : 0 < b) (ht : 0 ≤ total)
    (h₁ : v=s*m) (h₂ : r=m+b*v*total) (h₃ : w= -b*total) :
    s*r/(1-s*w) = v := by
  have h : 0 < 1-s*w := by
    rw [h₃]
    linarith [mul_nonneg (mul_nonneg hs.le hb.le) ht]
  apply (div_eq_iff h.ne').mpr
  rw [h₂,h₁,h₃]
  ring

assert_no_sorry recover
assert_no_sorry noStretch
assert_no_sorry freeMinor
end ReciprocalSeam.Transfer
