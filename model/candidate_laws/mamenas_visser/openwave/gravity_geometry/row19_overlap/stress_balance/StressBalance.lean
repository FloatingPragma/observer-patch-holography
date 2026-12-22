import Mathlib.Tactic
import Mathlib.Util.AssertNoSorry

namespace MV.StressBalance

/-- Reading an unchanged pair or a crossed pair conserves every common one-port
observable, whether signed clock mode, energy or its square. -/
theorem native_pair_sum {α : Type*} (f : α → ℝ) {a b c d : α}
    (retained : (a = c ∧ b = d) ∨ (a = d ∧ b = c)) :
    f c + f d = f a + f b := by
  rcases retained with ⟨rfl, rfl⟩ | ⟨rfl, rfl⟩ <;> ring

/-- Identically calibrated opposite recoils close in every observed pair. -/
theorem closed_recoil {a b c d : ℝ} (h : a+b = c+d) (gain : ℝ) :
    gain*(c-a) + gain*(d-b) = 0 := by
  linear_combination -gain*h

/-- Energy posted to the ordinary initially still rotors is even in their
polarity. Native pair-energy conservation alone does not pay this meter. -/
theorem two_rotor_energy {u v : ℝ} (h : u+v=0) :
    u^2 + v^2 = 2*u^2 ∧ (-u)^2 + (-v)^2 = 2*u^2 := by
  have key : v = -u := by linarith
  rw [key]
  constructor <;> ring

def weightDifference (v01 v02 v11 v12 : ℚ) : ℚ := (v01-v02-v11+v12)/12

/-- The original same-seam impulse law gives more collisions, equal total
absolute impulse, and less two-receiver kinetic work when charge rises. -/
theorem local_impulse_price :
    weightDifference (1/2) (1/2) 0 (1/2) = 1/24 ∧
    weightDifference (1/2) 1 0 (1/2) = 0 ∧
    weightDifference 1 4 0 1 = -(1/6) := by
  norm_num [weightDifference]

/-- The conditional total for any shared price of a location or its complete
address history is the same when the path laws agree. -/
theorem address_only {α : Type*} (outcomes : Finset α) (weight : α → ℝ)
    (high low : α → ℝ) (same : ∀ i ∈ outcomes, high i = low i) :
    ∑ i ∈ outcomes, weight i * high i = ∑ i ∈ outcomes, weight i * low i := by
  apply Finset.sum_congr rfl
  intro i hi
  rw [same i hi]

/-- Two opposite faces have zero net force for any scalar pressure.
On a sphere each normal is radial, so each torque component vanishes. -/
theorem face_pair_and_torque (p x y : ℝ) :
    p*x + p*(-x) = 0 ∧ x*(p*y)-y*(p*x)=0 := by
  constructor <;> ring

/-- Two homogeneous bulk completions sharing the observed energy drop have
opposite active-source signs. Both candidate final pressures are bounded by
the positive final energy density. Boundary traction would distinguish them. -/
theorem stress_sign_ambiguity (h : ℝ) (pos : 0<h) :
    (2*h-3*h)+3*(0:ℝ)<0 ∧ 0<(2*h-3*h)+3*(2*h/3) ∧
    0≤2*h/3 ∧ 2*h/3≤2*h := by
  constructor
  · linarith
  constructor
  · linarith
  constructor <;> linarith

theorem active_threshold (energy summedPressure : ℝ) :
    0 < energy+summedPressure ↔ -energy < summedPressure := by
  constructor <;> intro h <;> linarith

assert_no_sorry native_pair_sum
assert_no_sorry closed_recoil
assert_no_sorry two_rotor_energy
assert_no_sorry local_impulse_price
assert_no_sorry address_only
assert_no_sorry face_pair_and_torque
assert_no_sorry stress_sign_ambiguity
assert_no_sorry active_threshold

end MV.StressBalance
