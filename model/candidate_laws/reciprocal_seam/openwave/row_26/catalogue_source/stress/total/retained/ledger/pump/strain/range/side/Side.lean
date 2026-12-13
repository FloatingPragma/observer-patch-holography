import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry
namespace ReciprocalSeam.Side
set_option autoImplicit false

/-- The first response separates the two interior rows even though
a common exterior displacement is subsequently added. -/
theorem det (w z : ℝ) :
    w*(4*w/9-z)-w*(5*w/9-z) = -w^2/9 := by ring

/-- The measured net conductance and the three recovered ratios
determine both magnetic coefficients. -/
theorem masses (u v b c r f g k : ℝ) (hf : b=u*f) (hg : c=v*g)
    (hr : v=r*u) (hk : k=2*b+c) (h : 2*f+r*g ≠ 0) :
    u=k/(2*f+r*g) ∧ v=r*(k/(2*f+r*g)) := by
  have a : u=k/(2*f+r*g) := by
    apply (eq_div_iff h).mpr
    rw [hk,hf,hg,hr]
    ring
  exact ⟨a,hr.trans (congrArg (r*·) a)⟩

/-- Measured exterior residual equals the whole payment to the inside
when the contrast has no interior electric displacement at launch. -/
theorem payment (w k outer next : ℝ) (h : -57*(next-w)=outer+k*w/3) :
    (-57*(next-w)-outer)*w/108=k*w^2/324 := by rw [h]; ring

assert_no_sorry det
assert_no_sorry masses
assert_no_sorry payment
end ReciprocalSeam.Side
