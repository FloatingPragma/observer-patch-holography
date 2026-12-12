import Mathlib.Data.Fintype.Card
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum

/-! Finite scalar parts of the timing discrimination test. The source sector,
coherent probabilities and chart bounds are hypotheses of these statements. -/
namespace ReciprocalSeam.QuantumWindow

/-- Square of the linear majorant minus the squared response after clearing
125*(36-x). Equality at 6 is second order. -/
theorem majorant (x : ℝ) (hx : x ≤ 12) :
    125 * 36 * x ≤ 9 * (x+4)^2 * (36-x) := by
  have h := mul_nonneg (show 0 ≤ 16-x by linarith) (sq_nonneg (x-6))
  linarith

/-- For normalized spectral weights, a weighted tangent lower bound for the
reciprocal square root. The control uses t = x*(1-x/36). -/
theorem reciprocal_tangent {u v : ℝ} (hu : 0 < u) (hv : 0 < v) :
    3*u^2*v - v^3 ≤ 2*u^3 := by
  linarith [mul_nonneg (sq_nonneg (u-v)) (show 0 ≤ 2*u+v by linarith)]

/-- Jensen for the convex cube of a nonnegative frequency. -/
theorem cube_tangent {u v : ℝ} (hu : 0 ≤ u) (hv : 0 ≤ v) :
    3*u^2*v - 2*u^3 ≤ v^3 := by
  linarith [mul_nonneg (sq_nonneg (u-v)) (show 0 ≤ 2*u+v by linarith)]

theorem first_return {p m : ℝ} (hp : p = 36 - m/3) :
    10 ≤ p ↔ m ≤ 78 := by constructor <;> intro <;> linarith

/-- At a displacement of two free steps, cos(2φ) = 2c²-1. -/
theorem two_steps (a b c f : ℝ) :
    f*(a^2+b^2-2*(2*c^2-1)*a*b) =
    (f*c^2)*(a-b)^2 + (f*(1-c^2))*(a+b)^2 := by ring

theorem far_pairs {p q : ℝ} (hh : p ≤ 3/2) (hb : q ≤ 17/4) :
    (5*p+q)/4 ≤ 3 ∧ (8*p)/4 ≤ 3 := by constructor <;> linarith

/-- If the binary readings are each right with probability at least .99,
their total variation is at least .98. This contradicts the squared trace
distance bound when the squared input overlap exceeds .049. -/
theorem exclude {p q overlap : ℝ} (yes : 99/100 ≤ p) (no : q ≤ 1/100)
    (large : 49/1000 ≤ overlap) (information : (p-q)^2 ≤ 1-overlap) : False := by
  have h : 98/100 ≤ p-q := by linarith
  nlinarith [pow_le_pow_left₀ (by norm_num : (0:ℝ) ≤ 98/100) h 2]

/-- Scalar margin of the even/odd Gram block test after calibrating the
four overlaps. u² + penalty/(d+root) bounds the squared visibility loss. -/
theorem positive {d root u penalty visibility : ℝ}
    (hd : 575/1000 ≤ d) (hr : 533/1000 ≤ root)
    (hu : u ≤ (121/1000)^2) (hp : penalty ≤ 2*(75/1000)^2*(142/100)^2)
    (hv : 0 ≤ visibility)
    (law : 1-visibility^2 = u + penalty/(d+root)) :
    (1-visibility)/2 < 9/1000 := by
  have ha : penalty/(d+root) < 21/1000 := by
    apply (div_lt_iff₀ (by linarith : 0 < d+root)).mpr
    linarith
  have lower : (982/1000)^2 < visibility^2 := by linarith
  by_contra! h
  have bad : visibility ≤ 982/1000 := by linarith
  exact (not_lt_of_ge (pow_le_pow_left₀ hv bad 2)) lower

/-- A zero-error code must inject into its retained labels whenever equal
labels admit one common outcome. Use one label for hidden exposure and a
four-valued label per grant when the count is retained. -/
theorem common_record {Message Label Outcome : Type}
    [Fintype Message] [Fintype Label]
    (label : Message → Label) (possible : Message → Outcome → Prop)
    (common : ∀ i j, label i = label j → ∃ o, possible i o ∧ possible j o)
    (readout : Outcome → Message)
    (correct : ∀ i o, possible i o → readout o = i) :
    Fintype.card Message ≤ Fintype.card Label := by
  apply Fintype.card_le_of_injective label
  intro i j eq
  obtain ⟨o, hi, hj⟩ := common i j eq
  exact (correct i o hi).symm.trans (correct j o hj)

/-- In the units of the distance test let speed be c times kilometres per
megaparsec, and H the numerical value in km/s/Mpc. The curvature equation
is the cross-multiplied conclusion of ObservedSphere.vacuum_amplitude.
Only the same-horizon hypothesis licenses substituting the code entropy. -/
theorem rate_product {N sigma ell speed curvature H pi : ℝ}
    (area : (N*sigma)*(curvature*ell^2) = 3*pi)
    (clock : 3*H^2 = speed^2*curvature) :
    (H^2*sigma)*(N*ell^2) = pi*speed^2 := by
  have h1 := congrArg (fun x : ℝ => x * speed^2) area
  have h2 := congrArg (fun x : ℝ => x * (N*sigma*ell^2)) clock
  dsimp at h1 h2
  linarith only [h1,h2]

/- Central unit conversion. The printed length in metres is 1616255/10^41.
The product below uses a lower bound on pi. It needs no pixel calibration. -/
set_option exponentiation.threshold 512 in
theorem unit_margin :
    (1245443/1000:ℝ) * ((20*4^202) * (1616255/10^41)^2) <
      (314159/100000) * (299792458 * 30856775814913673000)^2 := by
  norm_num

/-- Conditional on the zero-error channel ceiling and the geometric branch,
even the least allowed rate is too high for the replacement at this ruler.
The two rounded inputs weaken the contradiction. -/
theorem sky_bound {H sigma : ℝ}
    (positive : 0 ≤ H) (capacity : sigma ≤ 346574/1000000)
    (geometric : 1245443/1000 < H^2*sigma) :
    599465/10000 < H ∧ 8762 < H*(14705/100) := by
  have h : 599465/10000 < H := by
    by_contra! h
    have upper := pow_le_pow_left₀ positive h 2
    have hs := mul_le_mul_of_nonneg_left capacity (sq_nonneg H)
    linarith only [upper,hs,geometric]
  constructor
  · exact h
  · linarith only [h]

end ReciprocalSeam.QuantumWindow
