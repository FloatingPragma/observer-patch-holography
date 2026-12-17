import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Sections 26 and 27. These are finite implications given the estimates in
the paper. The path measure, topology of the group and limits are analytic. -/
namespace ReciprocalSeamV4.TransportedAperture

/-- The sum of the projected conditional variances is bounded below by the
fluctuation of the rotating coefficient, regardless of the fixed offset. -/
theorem offset (second mean shift : ℝ) :
    second - mean^2 ≤ second + 2*shift*mean + shift^2 := by
  nlinarith [sq_nonneg (mean + shift)]

/-- Estimate the weight at high energies from a measured deficit
with a known absolute uncertainty on each correlation. -/
theorem escaped (equal delayed u low high weight mass cut : ℝ)
    (hc : 0 ≤ cut) (hv : weight ≤ 1/4)
    (measured : equal - delayed - 2*u ≤ low + high)
    (below : low ≤ cut*weight) (above : high ≤ mass) :
    equal - delayed - 2*u - cut/4 ≤ mass := by
  linarith [mul_le_mul_of_nonneg_left hv hc]

/-- At the source the incoming degree is -1 modulo four. Every next
vertex has four equal transverse contributions. -/
theorem axis (k a : ℕ → ℤ) (source : 4*a 0 - k 0 = 1)
    (step : ∀ i, k (i+1) = k i + 4*a (i+1)) (n : ℕ) :
    (∃ z : ℤ, k n = 4*z - 1) ∧ k n ≠ 0 := by
  have h : ∃ z : ℤ, k n = 4*z - 1 := by
    induction n with
    | zero => exact ⟨a 0, by linarith⟩
    | succ n ih =>
      obtain ⟨z,hz⟩ := ih
      exact ⟨z + a (n+1), by rw [step, hz]; ring⟩
  refine ⟨h, ?_⟩
  obtain ⟨z,hz⟩ := h
  omega

/-- Differential comparison used for the exponential moment. -/
theorem moment (s derivative weighted : ℝ) (lo : 0 ≤ s) (hi : s ≤ 1/4)
    (pos : 0 ≤ derivative) (estimate : derivative - weighted ≤ 4*s^2*derivative) :
    derivative ≤ 2*weighted := by
  have step : 0 ≤ 1/2 - 4*s^2 := by nlinarith
  linarith [mul_nonneg step pos]

/-- The error term in the repair comparison vanishes if both the
exponential and bad-set budget are small. -/
theorem exceptional (correlation base bound decay error ε : ℝ)
    (estimate : correlation ≤ decay*base + (1-decay)*error*bound)
    (h : 0 ≤ decay) (he : 0 ≤ error) (hb : 0 ≤ bound)
    (small : error ≤ ε) :
    correlation ≤ decay*base + ε*bound := by
  linarith [mul_le_mul_of_nonneg_right small hb,
    mul_nonneg (mul_nonneg h he) hb]

/-- Full SU(2) square in fundamental normalization, after multiplication by g². -/
theorem square (x y : ℝ) (unit : x^2+y^2=1) :
    2*(4*(1-x))-4*y^2 = (4*(1-x))^2/4 := by
  linarith

/-- Square pairs remove the sign of a contraction. The normalized
third moment recovers its product sign and has squared magnitude 8/d. -/
theorem third (d a b c : ℝ) :
    d * (d*a*b*c)^2 = 8 * (d/2*a^2) * (d/2*b^2) * (d/2*c^2) := by
  ring

theorem signed_readings :
    (8:ℚ)*(-80/2197)*(112/15625) = -14336/6865625 ∧
    (8:ℚ)*(16/169)*(16/625) = 2048/105625 := by
  norm_num

assert_no_sorry third
assert_no_sorry signed_readings
assert_no_sorry offset
assert_no_sorry escaped
assert_no_sorry axis
assert_no_sorry moment
assert_no_sorry exceptional
assert_no_sorry square
end ReciprocalSeamV4.TransportedAperture
