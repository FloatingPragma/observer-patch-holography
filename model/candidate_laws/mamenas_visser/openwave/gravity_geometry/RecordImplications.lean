import ObserverPatchHolography.EinsteinBranch.QuantitativeSmallBall
import ObserverPatchHolography.EinsteinBranch.DarkSector
import Mathlib.Util.AssertNoSorry

namespace MamenasVisserGravity

/-- True means a negative sign. These are the three single-shot SWAP outcomes. -/
def actuates (aa bb ab : Bool) : Bool := ab && !(aa && bb)

theorem pure_partner_booking (aa ab : Bool) : actuates aa false ab = ab := by
  cases aa <;> cases ab <;> rfl

/-- Raw source purity can vary from one trial to the next. The bath-end action
    agrees for a common AB word when the other stock gives positive BB. -/
theorem remote_word {X : Type*} (update : X → Bool → X) (initial : X)
    (records : List (Bool × Bool)) :
    records.foldl (fun x r => update x (actuates r.1 false r.2)) initial =
      records.foldl (fun x r => update x r.2) initial := by
  simp only [pure_partner_booking]

theorem shared_booking_covariance (w a₀ a₁ b₀ b₁ : ℝ) :
    ((1-w)*a₀*b₀ + w*a₁*b₁) -
      ((1-w)*a₀+w*a₁)*((1-w)*b₀+w*b₁) =
        w*(1-w)*(a₁-a₀)*(b₁-b₀) := by ring

theorem spectral_effect_fixed {A : Type*} [Monoid A] (u inv effect : A)
    (unitary : inv*u = 1) (commutes : effect*u = u*effect) :
    inv*(effect*u) = effect := by rw [commutes, ← mul_assoc, unitary, one_mul]

/-- If the two completions give the same radar data, a decoder must return
    one number for both. Their time-time tensor components are 0 and -4 a. -/
theorem indistinguishable_curvature_error (estimate a : ℝ) :
    2 * |a| ≤ max |estimate| |estimate + 4*a| := by
  have h := abs_sub (estimate + 4*a) estimate
  have identity : estimate + 4*a - estimate = 4*a := by ring
  rw [identity, abs_mul, abs_of_nonneg (by norm_num : (0:ℝ) ≤ 4)] at h
  linarith [le_max_left |estimate| |estimate+4*a|, le_max_right |estimate| |estimate+4*a|]

/-- At a fixed ordinary coupling, a shift of the vacuum/total-stress split
    preserves every component of the geometric equation. -/
theorem vacuum_split (geometry metric stress k Λ shift : ℝ) (h : k ≠ 0) :
    geometry+(Λ+shift)*metric-k*(stress+shift*metric/k) =
       geometry+Λ*metric-k*stress := by
  field_simp
  ring

/-- A nonzero measured entropy variation on a fixed-area chart is a
    finite lower bound on its proposed stationarity error. -/
theorem fixed_area_residual (s η ea es : ℝ) (ha : ea = 0)
    (joint : |s+η*ea| ≤ es) : |s| ≤ es := by simpa [ha] using joint

assert_no_sorry pure_partner_booking
assert_no_sorry remote_word
assert_no_sorry shared_booking_covariance
assert_no_sorry spectral_effect_fixed
assert_no_sorry indistinguishable_curvature_error
assert_no_sorry vacuum_split
assert_no_sorry fixed_area_residual
assert_no_sorry OPH.EinsteinBranch.Quantitative.small_ball_tensor_bound
assert_no_sorry OPH.EinsteinBranch.Quantitative.tensor_tendsto_zero
assert_no_sorry OPH.EinsteinBranch.overlap_response_difference_bound

end MamenasVisserGravity
