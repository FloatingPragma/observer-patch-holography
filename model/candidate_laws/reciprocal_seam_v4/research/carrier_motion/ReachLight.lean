import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-! Crossed first-response bins on four single-contact apertures. -/
namespace ReciprocalSeamV4.ReachLight

/-- For common launch fraction u and reader fraction v along the
    oriented material contacts, the two squared-range comparisons
    have these differences. Reverse roles if the order reverses. -/
theorem order (a b c d g u v : ℝ) (hg : -1 < g)
    (hs : 0 ≤ u) (h : u ≤ v)
    (x : c - a = 2 * (g + 1) * u)
    (y : b - d = 2 * (g + 1) * (v-u)) :
    a ≤ c ∧ d ≤ b := by
  constructor
  · linarith [mul_nonneg (show 0 ≤ g+1 by linarith) hs]
  · linarith [mul_nonneg (show 0 ≤ g+1 by linarith) (sub_nonneg.mpr h)]

/-- The two bin sums are disjoint even allowing arbitrary signed
    launch offsets and independent signed receiver offsets. -/
theorem crossed (f : ℝ → ℝ) (hf : Monotone f)
    (a b c d p q r s : ℝ) (x : a ≤ c) (y : d ≤ b)
    (aa : 2 < f a + p + r) (bb : f b + p + s ≤ 1)
    (cc : f c + q + r ≤ 2) (dd : 1 < f d + q + s) : False := by
  linarith [hf x, hf y]

/-- In a one-source row or one-receiver column arbitrary offsets can
    absorb all the measured delays. -/
theorem absorb (x y t u : ℝ) : ∃ a b, x+a=t ∧ y+b=u :=
  ⟨t-x, u-y, by linarith, by linarith⟩

/-- Transfer when the first overlap and two-step convolution vanish. -/
theorem late (x y z p q : ℝ)
    (first : x = 0) (cancel : p = 0)
    (second : y = 2*x-p/3) (third : z = 2*y-x-q/3) :
    y = 0 ∧ z = -q/3 := by constructor <;> linarith

/-- Two calibrated signed readings fix every normalized amplitude mask. -/
theorem weights (a b c y x : ℝ) (unit : a+b+c=1)
    (one : c-b=3*y) (two : -3*a+b+2*c=81*x) :
    b=(81*x+3-15*y)/9 ∧ c=b+3*y ∧ a=1-b-c := by
  constructor
  · linarith
  · constructor <;> linarith

/-- A nonzero measured angular contrast enforces a mask spread. -/
theorem spread (a b c : ℝ) :
    (c-b)^2 / 2 ≤ (a-1/3)^2 + (b-1/3)^2 + (c-1/3)^2 := by
  nlinarith [sq_nonneg (a-1/3), sq_nonneg (b+c-2/3)]

/-- The third response of a fixed signed receiver needs no normalization. -/
theorem transfer (a b c x y z : ℝ)
    (one : c-b=3*y) (two : -3*a+b+2*c=81*x)
    (third : -3*a-35*b+38*c=486*z) :
    z=2*y/9+x/6 := by linarith

assert_no_sorry transfer
assert_no_sorry weights
assert_no_sorry spread
assert_no_sorry order
assert_no_sorry crossed
assert_no_sorry absorb
assert_no_sorry late

end ReciprocalSeamV4.ReachLight
