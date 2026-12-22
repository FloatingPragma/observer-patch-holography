import Mathlib.Algebra.BigOperators.Fin
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Data.Fintype.Prod
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-!
# Probe 4 at the first free departure

The reader checks that the same directions are available in the coupled
arms, that the neighbours still carry singles and that the measured score
shifts have the stated form. A stay when no direction is available is the
same in both arms. Direction zero and a stay are distinct outcomes.
-/

namespace UnisonRelay.Steer

/-- This holds for any nonempty choice set, including any nonempty
subset of {-1,0,1}. The baseline can vary with direction but is common
to both arms. No tie-breaking convention is needed. -/
theorem monotone {s t α q u v : ℝ} (available : Set ℝ) (h : ℝ → ℝ)
    (increase : s < t) (positive : 0 < α) (hu : u ∈ available) (hv : v ∈ available)
    (first : ∀ d ∈ available, h d + s * α * q * d ≤ h u + s * α * q * u)
    (last : ∀ d ∈ available, h d + t * α * q * d ≤ h v + t * α * q * v) :
    0 ≤ q * (v - u) := by
  by_contra! wrong
  have neg := mul_neg_of_pos_of_neg (mul_pos (sub_pos.mpr increase) positive) wrong
  linarith only [first v hv, last u hu, neg]

/-- For a movement the probe's gain is -q. In the proposed calibration
the outward opening field is s α d. This is the transfer-first kinetic
change, before the new loop kick. It is not a measurement of recoil. -/
theorem positive_work {q s α d : ℝ} (charge : q = 1 ∨ q = -1)
    (pulse : |s| ≤ 1) (dir : |d| ≤ 1) (lo : 0 ≤ α) (hi : α ≤ 2 / 15) :
    11 / 180 ≤ (1 - 2 * q * s * α * d) / 12 := by
  have unit : |q| = 1 := by rcases charge with rfl | rfl <;> norm_num
  have bound : q * s * α * d ≤ 2 / 15 := by
    calc
      _ ≤ |q * s * α * d| := le_abs_self _
      _ = |s| * α * |d| := by rw [abs_mul, abs_mul, abs_mul, unit, one_mul, abs_of_nonneg lo]
      _ ≤ 1 * α * 1 := mul_le_mul (mul_le_mul_of_nonneg_right pulse lo) dir
        (abs_nonneg _) (by rwa [one_mul])
      _ ≤ 2 / 15 := by simpa using hi
  linarith

/-- Three fresh fair offers, read by appointment rank. Index 3 means
all three failed. Every offer up to and including departure is exposed. -/
def firstChoice (w : Bool × Bool × Bool) : Fin 4 :=
  if w.1 then 0 else if w.2.1 then 1 else if w.2.2 then 2 else 3

def visits (i : Fin 4) : ℕ := min (i.val + 1) 3

theorem multiplicities : ∀ i : Fin 4,
    (Finset.univ.filter (fun w => firstChoice w = i)).card * 2 ^ visits i = 8 := by
  decide

noncomputable def mass (i : Fin 4) : ℝ := 1 / 2 ^ visits i

/-- A new appointment order only permutes the assignment of outcomes to
ranks. With three independent fair offers the first-departure entropy is
7/4 bits. At the fair innovation price 1/48 per exposed odd comparison
the expected cost is 7/192. These are conditional on the order. -/
theorem order_invariant (rank : Equiv.Perm (Fin 4)) :
    (∑ i, mass (rank i) * (-Real.log (mass (rank i)))) = 7 / 4 * Real.log 2 ∧
    (∑ i, mass (rank i) * (visits (rank i) / (48 : ℝ))) = 7 / 192 := by
  have surprise (i : Fin 4) : -Real.log (mass i) = visits i * Real.log 2 := by
    rw [mass, Real.log_div (by norm_num) (by positivity), Real.log_one, Real.log_pow]
    ring
  constructor
  · rw [Equiv.sum_comp rank (fun i => mass i * (-Real.log (mass i)))]
    simp_rw [surprise]
    norm_num [Fin.sum_univ_succ, mass, visits]
    ring
  · rw [Equiv.sum_comp rank (fun i => mass i * (visits i / (48 : ℝ)))]
    norm_num [Fin.sum_univ_succ, mass, visits]

assert_no_sorry monotone
assert_no_sorry positive_work
assert_no_sorry multiplicities
assert_no_sorry order_invariant

end UnisonRelay.Steer
