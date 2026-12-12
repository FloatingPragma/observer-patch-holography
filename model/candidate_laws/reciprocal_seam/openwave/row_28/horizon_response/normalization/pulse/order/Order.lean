import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! A causal comparison invariant under one common terminal test.
The correspondence with physical causal events is external. -/

namespace ReciprocalSeam.PulseOrder
set_option autoImplicit false

/-- No convexity, closure, or homogeneity of the proposed order required.
One fixed output line is enough. Every represented comparison is preserved
by the shared tests. On the output line a lower weight is a legal refinement. -/
theorem compare {Cut Probe Mass : Type} [LinearOrder Mass] (precede : Cut → Cut → Prop)
    (mass : Probe → Cut → Mass) (line : Mass → Cut)
    (antisym : ∀ x y, precede x y → precede y x → x=y)
    (sep : Function.Injective line)
    (filter : ∀ q a b, precede a b → precede (line (mass q a)) (line (mass q b)))
    (lower : ∀ q a b, mass q b ≤ mass q a →
      precede (line (mass q a)) (line (mass q b)))
    (synthesize : ∀ a b, (∀ q, mass q b ≤ mass q a) → precede a b)
    (a b : Cut) : precede a b ↔ ∀ q, mass q b ≤ mass q a := by
  refine ⟨fun h q => ?_, synthesize a b⟩
  by_contra! bad
  exact bad.ne (sep (antisym _ _ (filter q _ _ h) (lower q b a bad.le)))

/-- The dimensionless ratio of four geometric weights is below the
equal-interval value for an affine central clock. -/
theorem cross_sign {r : ℝ} (hr : 0 < r) (inside : r < 1) :
    r/(1+r)^2 < 1/4 := by
  apply (div_lt_div_iff₀ (by positivity) (by norm_num : (0:ℝ)<4)).mpr
  nlinarith [mul_pos (sub_pos.mpr inside) (sub_pos.mpr inside)]

/-- The ratio uniquely selects the positive-curvature redshift factor. -/
theorem cross_unique {r s : ℝ} (hr : 0 < r) (hs : 0 < s)
    (ir : r < 1) (is' : s < 1)
    (cross : r/(1+r)^2=s/(1+s)^2) : r=s := by
  have h : (r-s)*(1-r*s)=0 := by
    linarith [(div_eq_div_iff (by positivity) (by positivity)).mp cross]
  have pos : 0 < 1-r*s := by nlinarith [mul_lt_mul_of_pos_left is' hr]
  exact sub_eq_zero.mp ((mul_eq_zero.mp h).resolve_right pos.ne')

assert_no_sorry compare
assert_no_sorry cross_sign
assert_no_sorry cross_unique
end ReciprocalSeam.PulseOrder
