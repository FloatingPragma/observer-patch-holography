import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! Three dated pulses between free clocks. Use the emitter's rest frame
at the middle emission. The first spatial direction follows the central ray.
The fifth component is normal to the unit de Sitter hyperboloid. The geodesic
expressions and the null-flight identification are geometric inputs. -/
namespace ReciprocalSeam.OneWay

/-- Time minus first spatial component of a future unit velocity. -/
theorem positive_gain {v x rest : ℝ} (ht : 0 < v)
    (hn : v^2 = 1 + x^2 + rest) (hr : 0 ≤ rest) : 0 < v-x := by
  by_contra h
  have hle : v ≤ x := by linarith
  nlinarith [pow_le_pow_left₀ ht.le hle 2]

/-- At either outer emission, let s be its signed time component and c its
normal component. A future null chord with time d, first component x and
normal component z is tangent there. As s is nonzero its normal component
cannot vanish. Thus time minus first component is strictly positive. -/
theorem positive_projection {s c d x z rest : ℝ}
    (hs : s ≠ 0) (hd : 0 < d)
    (tangent : c*z = s*d)
    (light : d^2 = x^2 + z^2 + rest) (hr : 0 ≤ rest) :
    0 < d-x := by
  have hz : z ≠ 0 := by
    intro h
    rw [h, mul_zero] at tangent
    exact mul_ne_zero hs hd.ne' tangent.symm
  by_contra h
  have hle : d ≤ x := by linarith
  nlinarith [sq_pos_of_ne_zero hz, pow_le_pow_left₀ hd.le hle 2]

/-- With a± and b± the hyperbolic sines of consecutive elapsed times,
the two interval ratios straddle the same positive factor. -/
theorem interval_bounds {am ap bm bp g dm xm dp xp : ℝ}
    (early : 0 < dm-xm) (late : 0 < dp-xp)
    (project_early : dm-xm = am - g*bm)
    (project_late : dp-xp = g*bp - ap) :
    g*bm < am ∧ ap < g*bp := by
  constructor <;> linarith

/-- No frequency normalization. Equal emitter spacings force strict
growth of receiver spacings on the constant positive curvature branch. -/
theorem stretch {a bm bp g : ℝ} (gain : 0 < g)
    (bounds : g*bm < a ∧ a < g*bp) : bm < bp := by
  exact lt_of_mul_lt_mul_left (bounds.1.trans bounds.2) gain.le

theorem affine_impossible {a b g : ℝ} (bounds : g*b < a ∧ a < g*b) :
    False := (lt_irrefl _) (bounds.1.trans bounds.2)

/-- Propagate three independent absolute timestamp tolerances. -/
theorem error_budget {u v w a b c e : ℝ}
    (hu : -e ≤ u-a ∧ u-a ≤ e) (hv : -e ≤ v-b ∧ v-b ≤ e)
    (hw : -e ≤ w-c ∧ w-c ≤ e) :
    -4*e ≤ (w-2*v+u)-(c-2*b+a) ∧ (w-2*v+u)-(c-2*b+a) ≤ 4*e := by
  constructor <;> linarith
/-- x = exp(-H*T), y = exp(-H*u), z = exp(-H*v). A common
comoving separation gives the two equalities with unknown offset k.
Subtracting eliminates both k and the relative epoch scale r. -/
theorem eliminate_epoch {x y z r k : ℝ} (hr : r ≠ 0)
    (first : 1 - r = k) (second : x - r*y = k) (third : x^2 - r*y*z = k) :
    x*(1-y) = y*(1-z) := by
  apply mul_left_cancel₀ hr
  nlinarith only [first, second, third, congrArg (fun t => x*t) first,
    congrArg (fun t => x*t) second]
end ReciprocalSeam.OneWay
