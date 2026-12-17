import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! Two enclosing contrasts. All physical identifications (radius,
    spherical support, area, clocks and energy) remain hypotheses. -/

namespace V5World.Enclosing

variable {ι : Type} [Fintype ι]

/-- x is the aperture lapse. h is inverse local lapse in each interior
    cell. Signed changes include redistribution at fixed total. -/
noncomputable def response (p h : ι → ℝ) (x : ℝ) : ℝ :=
  ∑ i, (1 - x * h i) * p i

theorem moments (p h : ι → ℝ) (x : ℝ) :
    response p h x = (∑ i, p i) - x * (∑ i, h i * p i) := by
  unfold response
  simp only [sub_mul, one_mul, mul_assoc, Finset.sum_sub_distrib, Finset.mul_sum]

noncomputable def total (x z A C : ℝ) : ℝ := (x*C - z*A)/(x-z)

theorem eliminate {x z : ℝ} (diff : x ≠ z) (M Q : ℝ) :
    total x z (M-x*Q) (M-z*Q) = M := by
  unfold total
  apply (div_eq_iff (sub_ne_zero.mpr diff)).2
  ring

theorem all_cells {x z : ℝ} (diff : x ≠ z) (p h : ι → ℝ) :
    total x z (response p h x) (response p h z) = ∑ i, p i := by
  rw [moments, moments, eliminate diff]

/-- A single area combination suffices to compare the totals even when
    the geometric and measured source profiles differ. -/
theorem exterior_iff {x z : ℝ} (diff : x ≠ z) (M Q : ℝ) (p h : ι → ℝ) :
    x*((M-z*Q) - response p h z) = z*((M-x*Q) - response p h x) ↔
    M = ∑ i, p i := by
  rw [moments, moments]
  constructor
  · intro e
    apply sub_eq_zero.mp
    have e' : (x-z)*(M - ∑ i, p i) = 0 := by linarith
    exact (mul_eq_zero.mp e').resolve_left (sub_ne_zero.mpr diff)
  · intro e
    rw [e]
    ring

/-- An offset common to the cells can match all transfers, agree at
    window x, and bias the inferred total on a nonzero load. -/
theorem offset {x z : ℝ} (diff : x ≠ z) (nx : x ≠ 0)
    (M Q c : ℝ) :
    total x z (M-x*Q) (M-z*Q+c*(1-z/x)*M) = (1+c)*M := by
  unfold total
  apply (div_eq_iff (sub_ne_zero.mpr diff)).2
  field_simp
  ring

theorem held (x y z M Q : ℝ) :
    (x-z)*(M-y*Q) = (y-z)*(M-x*Q) + (x-y)*(M-z*Q) := by ring

/-- Same measured total and unsupplied scale still need an independent
    conversion to energy and a common duration on the tested interval. -/
theorem units {a M G E P Δ k : ℝ} (balance : M = P)
    (conversion : E * Δ = 2*k*P) (units : a*Δ = 2*k*G) (duration : Δ ≠ 0) :
    a*M = G*E := by
  apply mul_right_cancel₀ duration
  rw [balance, mul_assoc G, conversion]
  calc
    a * P * Δ = (a*Δ)*P := by ring
    _ = _ := by rw [units]; ring

/-- One cut on two independent changes and a transfer null suffice
    with independent positive-response support bounds. hi and lo are
    the maximum and minimum positive weights on that support. -/
theorem endpoint_support {hi lo u v c d : ℝ} (upper : 0 < hi) (lower : 0 < lo)
    (centre : c ≤ hi*u) (outer : lo*v ≤ d)
    (load : c + d = hi + lo) (transfer : c - d = hi - lo)
    (exterior : u - v = 0) : u = 1 ∧ v = 1 := by
  have hup : 1 ≤ u := by
    apply le_of_mul_le_mul_left _ upper
    linarith
  have hlo : v ≤ 1 := by
    apply le_of_mul_le_mul_left _ lower
    linarith
  constructor <;> linarith

end V5World.Enclosing
