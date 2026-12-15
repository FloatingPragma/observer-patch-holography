import Mathlib.Data.Real.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! A finite regression on the words a detector reports. K is supplied data
(intended as −log p). The first-order changes of the logarithmic gaps are
likewise inputs. Projecting onto centered K need not reproduce every gap.
The projection's identification with a physical clock, metric or curvature
requires separate hypotheses. -/

namespace ReciprocalSeam.ModularDial

noncomputable section

variable {n : ℕ} (p K d : Fin n → ℝ)

def mean : ℝ := ∑ i, p i * K i

def capacity : ℝ := ∑ i, p i * (K i - mean p K)^2

def source : ℝ := ∑ i, d i * K i

def gap (i : Fin n) : ℝ := -d i / p i

def cross (u : Fin n → ℝ) : ℝ :=
  ∑ i, p i * (K i - mean p K) * u i

def slope (u : Fin n → ℝ) : ℝ := cross p K u / capacity p K

def loss (u : Fin n → ℝ) (b : ℝ) : ℝ :=
  ∑ i, p i * (u i - b * (K i - mean p K))^2

theorem gap_centered (hp : ∀ i, 0 < p i) (hd : ∑ i, d i = 0) :
    mean p (gap p d) = 0 := by
  have he (i : Fin n) : p i * gap p d i = -d i := by
    unfold gap
    have hi := hp i
    field_simp
  simp only [mean, he, Finset.sum_neg_distrib, hd, neg_zero]

theorem normal_equation (u : Fin n → ℝ) (hc : 0 < capacity p K) :
    capacity p K * slope p K u = cross p K u := by
  unfold slope
  field_simp

theorem modular_slope (hp : ∀ i, 0 < p i) (hd : ∑ i, d i = 0)
    (hc : 0 < capacity p K) :
    capacity p K * slope p K (gap p d) = -source K d := by
  rw [normal_equation p K _ hc]
  have he (i : Fin n) : p i * (K i - mean p K) * gap p d i =
      d i * mean p K - d i * K i := by
    unfold gap
    have hi := hp i
    field_simp
    ring
  simp only [cross, source, he, Finset.sum_sub_distrib, ← Finset.sum_mul, hd,
    zero_mul, zero_sub]

/-- A common additive offset in all inferred gap derivatives cancels. -/
theorem offset (u : Fin n → ℝ) (a : ℝ) (hn : ∑ i, p i = 1) :
    slope p K (fun i => u i + a) = slope p K u := by
  have hz : (∑ i, p i * (K i - mean p K)) = 0 := by
    simp only [mul_sub, Finset.sum_sub_distrib, ← Finset.sum_mul, hn, one_mul,
      mean, sub_self]
  unfold slope cross
  simp only [mul_add, Finset.sum_add_distrib, ← Finset.sum_mul, hz, zero_mul,
    add_zero]

private theorem expansion (u : Fin n → ℝ) (b : ℝ) :
    loss p K u b = (∑ i, p i * (u i)^2) + capacity p K * b^2 -
      cross p K u * (2*b) := by
  unfold loss capacity cross
  rw [Finset.sum_mul, Finset.sum_mul, ← Finset.sum_add_distrib,
      ← Finset.sum_sub_distrib]
  apply Finset.sum_congr rfl
  intro i _
  ring

/-- Exact penalty for trying another dial, in the detector's weighted norm. -/
theorem excess (u : Fin n → ℝ) (b : ℝ) (hc : 0 < capacity p K) :
    loss p K u b - loss p K u (slope p K u) =
      capacity p K * (b - slope p K u)^2 := by
  rw [expansion, expansion, ← normal_equation p K u hc]
  ring

theorem unique_minimum (u : Fin n → ℝ) (b : ℝ) (hc : 0 < capacity p K)
    (hb : b ≠ slope p K u) :
    loss p K u (slope p K u) < loss p K u b := by
  apply sub_pos.mp
  rw [excess p K u b hc]
  exact mul_pos hc (sq_pos_of_ne_zero (sub_ne_zero.mpr hb))

/-- Scalar coefficient only. P denotes π. Both the fifth-power gain response
and the indicated geometric response to its coefficient are supplied. -/
theorem curvature {C α ρ P m δA δG : ℝ} (hc : 0 < C)
    (ha : δA = α * m^5) (hg : δG = 30 * α * m^2)
    (hn : 16 * C * α = 8 * P^2 * ρ / 15) :
    m^3 * δG = 30 * δA ∧ δG = P^2 * ρ * m^2 / C := by
  rw [ha, hg]
  constructor
  · ring
  · have hx : 30 * C * α = P^2 * ρ := by
      calc
        _ = (15 / 8) * (16 * C * α) := by ring
        _ = _ := by rw [hn]; ring
    rw [← hx]
    field_simp

assert_no_sorry gap_centered
assert_no_sorry normal_equation
assert_no_sorry modular_slope
assert_no_sorry offset
assert_no_sorry excess
assert_no_sorry unique_minimum
assert_no_sorry curvature

end
end ReciprocalSeam.ModularDial
