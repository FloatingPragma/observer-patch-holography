import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-! The support argument for the 15-site echo ruler. Norming functionals
are chosen at the three specified displacements. The common lift and the
path readings are independent hypotheses checked by panel.py. -/

namespace EchoPanel

/-- The first functional reads (1,1,1,-1) on e,f,g,h. -/
theorem first (e f g h : ℝ)
    (he : e ≤ 1) (hf : f ≤ 1) (hg : g ≤ 1) (hh : -1 ≤ h)
    (length : e+f+g-h = 4) :
    e = 1 ∧ f = 1 ∧ g = 1 ∧ h = -1 ∧ h+f-(2*f-e-g) = 0 := by
  constructor
  · linarith
  exact ⟨by linarith, by linarith, by linarith, by linarith⟩

/-- Apply also after interchanging e and g. The last bound is the one-visit
echo between the station at x = 2f-e-g and the station at h. -/
theorem second (e f g h : ℝ)
    (he : -1 ≤ e) (hf : f ≤ 1) (hg : g ≤ 1) (hh : h ≤ 1)
    (length : -e+f+g = 3) (echo : 2*f-e-g-h ≤ 1) :
    e = -1 ∧ f = 1 ∧ g = 1 ∧ h = 1 ∧ h+f-(2*f-e-g) = 0 := by
  exact ⟨by linarith, by linarith, by linarith, by linarith, by linarith⟩

/-- No third coordinate is invisible to all three supports on this basis. -/
theorem separating (a b c : ℝ) (abc : a+b+c = 0) (bc : -a+b+c = 0)
    (ab : a+b-c = 0) : a = 0 ∧ b = 0 ∧ c = 0 := by
  exact ⟨by linarith, by linarith, by linarith⟩

/-- A pair with independent upper routes to the ends of a measured
long path has a unique length when the triangle bounds touch. -/
theorem bounds (d l u v w : ℝ)
    (long : l ≤ u+d+v) (upper : d ≤ w) (touch : w = l-u-v) :
    d = w := by linarith

assert_no_sorry first
assert_no_sorry second
assert_no_sorry separating
assert_no_sorry bounds

end EchoPanel
