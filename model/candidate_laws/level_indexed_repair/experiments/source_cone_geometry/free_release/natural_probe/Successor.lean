import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Ring.Commute
import Mathlib.Util.AssertNoSorry

namespace OPH.NaturalFlight

/-- In area coordinates ds² = −A dt² + B dr² + r² dΩ², on a fixed
orbital plane, a timelike tracer with E=A t' and L=r² φ' has a fixed
squared radial velocity on each visit to a common stationary point.
The following starts from that normalization in units c=1. -/
theorem radial_sq_fixed (B v w K : ℝ) (hB : B ≠ 0)
    (hv : B*v^2=K) (hw : B*w^2=K) : v^2=w^2 :=
  mul_left_cancel₀ hB (hv.trans hw.symm)

/-- Once registered position, E and signed L are fixed, radial speed fixes
the whole oriented velocity. A unique free continuation and a time-independent
complete detector give one successor for each such velocity. Among any three
resolved successors, two must therefore agree. -/
theorem two_successors {Station : Type*} (observe : ℝ → Station)
    (u v w : ℝ) (hv : u^2=v^2) (hw : u^2=w^2) :
    observe u = observe v ∨ observe u = observe w ∨ observe v = observe w := by
  rcases eq_or_eq_neg_of_sq_eq_sq u v hv with h | h
  · exact Or.inl (congrArg observe h)
  rcases eq_or_eq_neg_of_sq_eq_sq u w hw with k | k
  · exact Or.inr (Or.inl (congrArg observe k))
  · exact Or.inr (Or.inr (congrArg observe (neg_injective (h.symm.trans k))))

assert_no_sorry radial_sq_fixed
assert_no_sorry two_successors
end OPH.NaturalFlight
