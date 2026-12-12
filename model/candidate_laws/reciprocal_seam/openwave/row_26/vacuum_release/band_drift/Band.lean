import Mathlib.Tactic
import Mathlib.Util.AssertNoSorry

/-! Scalar identities for compensated band motion in face pitch units. -/
namespace OPH.ReciprocalSeam.ColdBand

/-- Relative sublattice phase b eliminates the weighted mean displacement.
    Half the minimum on the left is the relaxed energy curvature. -/
theorem recoil {w : ℝ} (hw : 0 < w) (s z b : ℝ) :
    z - s^2/w ≤ z - 2*b*s + w*b^2 := by
  have h : 0 ≤ (w*b-s)^2 := sq_nonneg _
  field_simp
  nlinarith

theorem attained {w : ℝ} (hw : 0 < w) (s z : ℝ) :
    z - 2*(s/w)*s + w*(s/w)^2 = z - s^2/w := by
  field_simp
  ring

/-- One recoil measurement and a translated phase comparison. -/
theorem two_harmonics (a b d : ℝ) :
    d^2 * ((a+b) - 3*(-b)) = a*d^2 + b*(2*d)^2 := by
  ring

/-- The two oblique hops have squared radial cosine 1/4. The upright
    hop has squared radial cosine 1. Each squared hop length is 1/3. -/
theorem three_directions (t h A D x : ℝ) :
    let angled := t*(1+h*(D-A/2)*x)
    let upright := t*(1+h*(D+A)*x)
    (2*angled+upright)/2 = 3/2*t*(1+h*D*x) ∧
    (2*angled/12+upright/3)/2 = t/4*(1+h*(D+A/2)*x) ∧
    (2*angled/4)/2 = t/4*(1+h*(D-A/2)*x) := by
  dsimp
  refine ⟨?_, ?_, ?_⟩ <;> ring

/-- The static phase slope is the negative coefficient of inverse radius. -/
theorem work_prediction (t h D : ℝ) :
    t/4*(3*t*h*D/2) = 3*t^2*h*D/8 := by ring

/-- The same static force and measured recoil, but an observable change
    of phase reference by the load term, excludes a shared fractional rate. -/
theorem two_loads {e f : ℝ} (he : 0 < e) (hf : 0 < f) :
    f/(e+24) < f/e := by
  exact div_lt_div_of_pos_left hf he (by linarith)

theorem common_speed {e f v : ℝ} (he : 0 < e) (hf : 0 < f) (hv : 0 < v) :
    v*(f/(e+24)) < v*(f/e) := by
  exact mul_lt_mul_of_pos_left (two_loads he hf) hv

/-- Coefficient after integrating the affine perturbation up to time t. -/
theorem affine_time (b g t : ℝ) :
    b*g*(t^2/2-t*t) = -(t^2/2)*(b*g) := by ring

/-- Follow any path of n lattice shifts. At point i evaluate the residual
    slope in the direction of step j. A mixed second-difference bound C
    and first-step errors at most C give a quadratic bound on the value. -/
theorem mesh_affine (e : ℕ → ℝ) (g : ℕ → ℕ → ℝ) (C : ℝ)
    (start : e 0 = 0)
    (step : ∀ i, e (i+1) - e i = g i i)
    (initial : ∀ j, |g 0 j| ≤ C)
    (second : ∀ i j, |g (i+1) j - g i j| ≤ C)
    (n : ℕ) : |e n| ≤ (n : ℝ)*(n+1)*C/2 := by
  have slopes : ∀ i j, |g i j| ≤ ((i : ℝ)+1)*C := by
    intro i
    induction i with
    | zero => simpa using initial
    | succ i ih =>
      intro j
      have tri := abs_add_le (g (i+1) j - g i j) (g i j)
      rw [sub_add_cancel] at tri
      push_cast
      linarith [second i j, ih j]
  induction n with
  | zero => simp [start]
  | succ n ih =>
    have tri := abs_add_le (e (n+1) - e n) (e n)
    rw [sub_add_cancel, step] at tri
    push_cast
    linarith [slopes n n]

assert_no_sorry recoil
assert_no_sorry attained
assert_no_sorry two_harmonics
assert_no_sorry three_directions
assert_no_sorry work_prediction
assert_no_sorry two_loads
assert_no_sorry common_speed
assert_no_sorry affine_time
assert_no_sorry mesh_affine
end OPH.ReciprocalSeam.ColdBand
