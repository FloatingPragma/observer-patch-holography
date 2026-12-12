import Mathlib.Tactic
import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Util.AssertNoSorry

/-!
An optical measurement, an exterior decoder, and a stock-only change of the
heralded ensemble. No identification of a face with a proper ball is assumed.
-/

namespace OPH.MarkedAperture

set_option autoImplicit false

/-- A decoder that always recovers the two stock letters needs at least
their product cardinality, even when it uses an arbitrary message alphabet. -/
theorem decoder_bound {M : Type*} [Fintype M] (a b : ℕ)
    (encode : Fin a × Fin b → M) (read : M → Fin a × Fin b)
    (recover : ∀ w, read (encode w) = w) : a * b ≤ Fintype.card M := by
  have inj : Function.Injective encode := Function.LeftInverse.injective recover
  simpa using Fintype.card_le_of_injective encode inj

/-- The other face of the receiving edge has zero projection onto the
launch. Taking marked minus blank and dividing by a pilot cancels the
background, step gain and launch orientation. -/
theorem impulse_ratio (a p gain background read blank pilot : ℝ)
    (ha : 0 < a) (hp : 0 < p) (hg : gain ≠ 0)
    (hread : read = background + gain / a) (hblank : blank = background)
    (hpilot : pilot = gain / p) :
    pilot / (read - blank) = a / p := by
  rw [hread, hblank, hpilot, add_sub_cancel_left]
  field_simp

/-- Two incident private bonds see upper singles. The third bond sees a
fair weak neighbour. The readout per label change is calibrated on separate
copies and the directions fix the charge classes. -/
def closed (a b : ℝ) : ℝ := 17*a + 16*b
noncomputable def spare (a b : ℝ) : ℝ := (101*a + 97*b)/4

/-- With both independent stock changes on the same three masks, preserving
each conditional mean energy fixes the tilt up to scale. -/
theorem unique_stock_tilt (a b c d : ℝ) :
    (spare c d = 0 ∧ closed a b = 0 ∧ spare a b + closed c d = 0) ↔
      ∃ t : ℝ, a = 64*t ∧ b = -68*t ∧ c = 97*t ∧ d = -101*t := by
  unfold spare closed
  constructor
  · rintro ⟨h₀,h₁,h₂⟩
    refine ⟨a/64, ?_, ?_, ?_, ?_⟩ <;> linarith
  · rintro ⟨t,rfl,rfl,rfl,rfl⟩
    constructor
    · ring
    · constructor <;> ring

/-- Holding the three incoming mask weights equal, only the first one
tests B for a vacancy. The other two use the prepared vacancy. -/
noncomputable def accepted (t : ℝ) : ℝ := (1/7 + 64*t)/(2 + (1/7 + 64*t))

theorem accepted_derivative : HasDerivAt accepted (64*98/225) 0 := by
  have h : HasDerivAt (fun x : ℝ => 1/7 + 64*x) 64 0 := by
    simpa using (((hasDerivAt_id' (0 : ℝ)).const_mul 64).const_add (1/7))
  convert h.div (h.const_add 2) (by norm_num) using 1
  norm_num

/-- The two interchangeable mask probabilities are each (1-x)/2. -/
noncomputable def maskEntropy (x : ℝ) : ℝ :=
  -(x * Real.log x + (1-x) * Real.log ((1-x)/2))

theorem mask_derivative : HasDerivAt maskEntropy (Real.log 7) (1/15) := by
  have hx := hasDerivAt_id' (1/15 : ℝ)
  have hy := hx.const_sub 1
  have hz := hy.div_const 2
  have h := ((hx.mul (hx.log (by norm_num))).add
    (hy.mul (hz.log (by norm_num)))).neg
  have hlog : Real.log (7/15) = Real.log 7 + Real.log (1/15) := by
    rw [← Real.log_mul (by norm_num) (by norm_num)]
    congr 1
    ring
  convert h using 1
  norm_num
  linarith

/-- The derivative with respect to a change of stock preparation, without
a change of enrollment lottery. -/
theorem stock_entropy :
    HasDerivAt (fun t => maskEntropy (accepted t)) (Real.log 7 * (64*98/225)) 0 := by
  have h : HasDerivAt maskEntropy (Real.log 7) (accepted 0) := by
    rw [show accepted 0 = 1/15 by norm_num [accepted]]
    exact mask_derivative
  exact h.comp 0 accepted_derivative

/-- All normalized tangent directions on the mask algebra, including
asymmetric changes to the two large masks. Quantities are evaluated in
hexagons, nats and calibrated contact-energy units. -/
theorem mask_identity (u v w : ℝ) (hz : u+v+w=0) :
    let s := -u*Real.log (1/15) - (v+w)*Real.log (7/15)
    let area := u+2*v+2*w
    let energy := (4559*u + 2629*v + 2629*w)/168
    s + Real.log 7 * area = 0 ∧
    s = 84*Real.log 7/965 * energy := by
  have hlog : Real.log (7/15) = Real.log 7 + Real.log (1/15) := by
    rw [← Real.log_mul (by norm_num) (by norm_num)]
    congr 1
    ring
  dsimp
  rw [hlog, show w = -u-v by linarith]
  constructor <;> ring

/-- A region comprising both touched faces has fixed area. Its stationarity
residual on a unit transfer to the first mask is strictly positive. -/
theorem whole_incident_residual (η : ℝ) :
    0 < Real.log 7 + η * ((3 : ℝ)-3) := by
  simpa using Real.log_pos (show (1 : ℝ) < 7 by norm_num)

/-- All rejected runs have the small face. Counting them as well as the
accepted ones removes the marked area slope for any vacancy probability. -/
theorem unconditioned (r : ℝ) (hr : 0 ≤ r) :
    (2+r)/3 * (2-r/(2+r)) + (1-r)/3 * 1 = 5/3 := by
  have h : 2+r ≠ 0 := by linarith
  field_simp
  ring

/-- Any fixed-mask optical readout is blind to the two parked stocks.
One inferred energy must miss by at least half their measured gap. -/
theorem fixed_mask_error (x y z ε : ℝ) (gap : y - x = 17)
    (hx : |x-z| ≤ ε) (hy : |y-z| ≤ ε) : 17/2 ≤ ε := by
  obtain ⟨a,b⟩ := abs_le.mp hx
  obtain ⟨c,d⟩ := abs_le.mp hy
  linarith

/-- If a hexagon has calibrated area a and capacity density log(7)/a,
the indicated conversion is fixed. This is not a measurement of G. -/
theorem conditional_scale (a : ℝ) (ha : 0 < a) :
    1 / (4 * (Real.log 7 / a)) = a / (4 * Real.log 7) := by
  have h := Real.log_pos (show (1 : ℝ)<7 by norm_num)
  field_simp

assert_no_sorry decoder_bound
assert_no_sorry impulse_ratio
assert_no_sorry unique_stock_tilt
assert_no_sorry stock_entropy
assert_no_sorry mask_identity
assert_no_sorry whole_incident_residual
assert_no_sorry unconditioned
assert_no_sorry fixed_mask_error
assert_no_sorry conditional_scale

end OPH.MarkedAperture
