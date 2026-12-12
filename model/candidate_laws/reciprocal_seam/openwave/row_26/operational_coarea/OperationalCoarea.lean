import ObserverPatchHolography.EinsteinBranch.TileCapacity
import Mathlib.Util.AssertNoSorry

/-! Stationarity of an exchange meter, and a finite test of its spatial interpretation.

All empirical identities parameterize these lemmas. The reader is a commissioned
stock comparison. No identification with a proper spacetime measure is assumed.
-/

namespace OPH.OperationalCoarea

open scoped BigOperators

set_option autoImplicit false

/-- A sharp idle and a sharp swap give distinguishable endpoint receipts. -/
def enabled {α : Type*} [DecidableEq α] (a b : α) : ℕ := if a = b then 0 else 1

/-- The other birth orientation is quiet precisely when neither guard carries
the actual hub label. Its extra alternative is the two-direction Gram area. -/
theorem quiet_alternative {α : Type*} [DecidableEq α] (hub x y : α) :
    (if x ≠ hub ∧ y ≠ hub then 2 else 1 : ℕ) =
      1 + enabled hub x * enabled hub y := by
  by_cases a : hub = x <;> by_cases b : hub = y <;> simp_all [enabled, eq_comm]

/-- A fair withheld pair of switches has disjoint terminal records at even
and odd parity precisely when both exchanges can be distinguished from idle.
With a silent leg even and odd give the same two records up to order. -/
theorem parity_readout (x y : Bool) :
    let even₀ := (false, false)
    let even₁ := (x, y)
    let odd₀ := (false, y)
    let odd₁ := (x, false)
    (if x && y then
      even₀ ≠ odd₀ ∧ even₀ ≠ odd₁ ∧ even₁ ≠ odd₀ ∧ even₁ ≠ odd₁
    else
      (even₀ = odd₀ ∧ even₁ = odd₁) ∨ (even₀ = odd₁ ∧ even₁ = odd₀)) := by
  cases x <;> cases y <;> decide

variable {I J K : Type*} [Fintype I] [Fintype J]

/-- Plug the independent binary aperture comparison into the finite tile bound.
The zero multiplier of the measured volume is allowed since the equality
with the completion count holds history by history on this aperture. -/
theorem aperture_stationary (t V A P : I → ℝ)
    (ht : ∑ i, t i = 0) (hv : ∑ i, t i * V i = 0)
    (ha : ∀ i, A i = 0 ∨ A i = 1)
    (hp : ∀ i, P i = (1 + A i) / 1056) :
    ∑ i, t i * (-Real.log (P i) + Real.log 2 * A i) = 0 := by
  have hpos (i : I) : 0 < 1 + A i := by
    rcases ha i with h | h <;> rw [h] <;> norm_num
  have h := EinsteinBranch.TileCapacity.fixed_volume_capacity_bound
    t V A (fun i => 1 + A i) P 1056 (Real.log 2) 0 0 0 0
    (by norm_num) hpos
    (fun i => by rw [hp]; exact div_pos (hpos i) (by norm_num)) ht hv
    (fun i => by rcases ha i with h | h <;> norm_num [h])
    (fun i => by
      rw [hp, div_self (ne_of_gt (div_pos (hpos i) (by norm_num : (0 : ℝ) < 1056)))]
      norm_num)
  simpa using h

noncomputable def variation (t f : I → ℝ) : ℝ := ∑ i, t i * f i

/-- An exact linear certificate on the individual openings works on every
real reweighting annihilating the reference rows. -/
theorem dual_zero (t f : I → ℝ) (rows : J → I → ℝ) (c : J → ℝ)
    (hrow : ∀ j, variation t (rows j) = 0)
    (hdual : ∀ i, f i = ∑ j, c j * rows j i) : variation t f = 0 := by
  calc
    variation t f = ∑ j, c j * variation t (rows j) := by
      unfold variation
      simp_rw [hdual, Finset.mul_sum]
      rw [Finset.sum_comm]
      exact Finset.sum_congr rfl fun j _ => Finset.sum_congr rfl fun i _ => by ring
    _ = 0 := by simp [hrow]

/-- Stationarity of a secant-corrected mask with a factored gradient forces
the rational row to vanish. The nonzero factor can contain several logs. -/
theorem factored_constraint (t g row : I → ℝ) (a L : ℝ) (hne : L ≠ 0)
    (ht : ∑ i, t i = 0) (hg : ∀ i, g i = a + L * row i)
    (hstat : variation t g = 0) : variation t row = 0 := by
  have h : variation t g = (∑ i, t i) * a + L * variation t row := by
    unfold variation
    simp_rw [Finset.sum_mul, Finset.mul_sum, ← Finset.sum_add_distrib]
    exact Finset.sum_congr rfl fun i _ => by rw [hg]; ring
  rw [ht, zero_mul, zero_add, hstat] at h
  exact (mul_eq_zero.mp h.symm).resolve_left hne

/-- If trigger rows force zero volume variation then no first-order change
of a mask with a nonzero radial volume slope is needed. -/
theorem radial_freeze (dV radial weight : ℝ) (hne : radial ≠ 0)
    (hv : dV = 0) (h : dV + weight * radial = 0) : weight = 0 := by
  rw [hv, zero_add] at h
  exact (mul_eq_zero.mp h).resolve_right hne

/-- Every signed entropy and area variation vanishes if each panel has a
dual certificate for area, entropy or entropy equality to a zero-area panel.
The three-way classification is checked on every column by translations.py. -/
theorem translated_obstruction (s a : K → ℝ) (η : ℝ) (he : 0 < η)
    (hstat : ∀ k, s k + η * a k = 0)
    (hc : ∀ k, a k = 0 ∨ s k = 0 ∨ ∃ j, s k = s j ∧ a j = 0) :
    ∀ k, a k = 0 ∧ s k = 0 := by
  have zero (j : K) (h : a j = 0) : s j = 0 := by simpa [h] using hstat j
  intro k
  have hs : s k = 0 := by
    rcases hc k with h | h | ⟨j, h, hj⟩
    · exact zero k h
    · exact h
    · exact h.trans (zero j hj)
  have h := hstat k
  rw [hs, zero_add] at h
  exact ⟨(mul_eq_zero.mp h).resolve_left he.ne', hs⟩

end OPH.OperationalCoarea

assert_no_sorry OPH.OperationalCoarea.quiet_alternative
assert_no_sorry OPH.OperationalCoarea.parity_readout
assert_no_sorry OPH.OperationalCoarea.aperture_stationary
assert_no_sorry OPH.OperationalCoarea.dual_zero
assert_no_sorry OPH.OperationalCoarea.factored_constraint
assert_no_sorry OPH.OperationalCoarea.radial_freeze
assert_no_sorry OPH.OperationalCoarea.translated_obstruction
