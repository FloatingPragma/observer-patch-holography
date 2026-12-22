import Mathlib.Data.Matrix.Basis
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Data.Complex.Basic
import Mathlib.MeasureTheory.Integral.Bochner.Basic
import Mathlib.Tactic
import Mathlib.Util.AssertNoSorry
import ObserverPatchHolography.EinsteinBranch.QuantitativeSmallBall

open scoped BigOperators Matrix

namespace MamenasVisser.OrdinaryMatter

theorem sector_modular (s r count total : ℝ) (hs : 0 < s) (hr : 0 < r) :
    -count * Real.log (s/3) - (total-count)*Real.log (r/3) =
    -total*Real.log (r/3) + Real.log (r/s)*count := by
  rw [Real.log_div hs.ne' (by norm_num), Real.log_div hr.ne' (by norm_num),
    Real.log_div hr.ne' hs.ne']
  ring

theorem identical_sector_ledger {α : Type*} [Fintype α] (p q f : α → ℝ)
    (same : ∀ i, p i = q i) : ∑ i, f i * p i = ∑ i, f i * q i := by
  simp_rw [same]

theorem area_floor (s η a b : ℝ) (same : a = b) (positive : 0 < s) :
    0 < s + η*(a-b) := by simpa [same] using positive

/-- Each Kraus contribution to a branch matrix element is invariant under
an arbitrary phase supplied on that branch, including spectator indices. -/
theorem phase_branch (a b q z : ℂ) (unit : z*star z=1) :
    (z*a)*q*star (z*b) = a*q*star b := by
  rw [star_mul]
  calc
    _ = (z*star z)*(a*q*star b) := by ring
    _ = _ := by rw [unit, one_mul]

/-- Commutation with all matrix units forces scalar action. The argument
also applies to each external row/column pair in a larger tensor product. -/
theorem units_force_scalar {ι : Type*} [Fintype ι] [DecidableEq ι]
    (A : Matrix ι ι ℂ) (c : ι)
    (h : ∀ i j, A * Matrix.single i j 1 = Matrix.single i j 1 * A) :
    ∀ i j, A i j = if i = j then A c c else 0 := by
  intro i j
  have e := congrArg (fun M : Matrix ι ι ℂ => M i c) (h j c)
  by_cases t : i=j
  · subst i
    simpa using e
  · simpa [t] using e

def spin (i : Fin 3) : Matrix (Fin 3) (Fin 3) ℂ :=
  ![![![0,0,0],![0,0,-1],![0,1,0]], ![![0,0,1],![0,0,0],![-1,0,0]],
    ![![0,-1,0],![1,0,0],![0,0,0]]] i

/-- The three spin-one cross-product generators produce every matrix unit. -/
theorem spin_units (i j : Fin 3) :
    spin i * spin j + (if i=j then 1 else 0) = Matrix.single j i 1 := by
  fin_cases i <;> fin_cases j <;> ext a b <;> fin_cases a <;> fin_cases b <;>
    norm_num [spin, Matrix.mul_apply, Matrix.single, Matrix.one_apply, Fin.sum_univ_succ]

theorem commutant_is_scalar (A : Matrix (Fin 3) (Fin 3) ℂ)
    (h : ∀ i, A*spin i = spin i*A) (c : Fin 3) :
    ∀ i j, A i j = if i=j then A c c else 0 := by
  apply units_force_scalar A c
  intro i j
  rw [← spin_units j i]
  have hp : A*(spin j*spin i)=(spin j*spin i)*A := by
    rw [← Matrix.mul_assoc, h j, Matrix.mul_assoc, h i, Matrix.mul_assoc]
  by_cases q : j=i
  · subst j
    simpa [mul_add, add_mul] using hp
  · simp [q, hp]

open MeasureTheory

/-- A state-dependent acceptance of a volume-preserving booking preserves
the ensemble when its acceptance probability is itself booking-invariant. -/
theorem stationary_booking {X : Type*} [MeasurableSpace X] (μ : Measure X)
    (T : X ≃ᵐ X) (rotation : MeasurePreserving T μ μ) (p f : X → ℝ)
    (fixed : ∀ x, p (T x) = p x)
    (quiet : Integrable (fun x => (1-p x)*f x) μ)
    (before : Integrable (fun x => p x*f x) μ)
    (after : Integrable (fun x => p x*f (T x)) μ) :
    (∫ x, ((1-p x)*f x + p x*f (T x)) ∂μ) = ∫ x, f x ∂μ := by
  have live : (∫ x, p x*f (T x) ∂μ) = ∫ x, p x*f x ∂μ := by
    simpa only [fixed] using rotation.integral_comp' (fun x => p x*f x)
  rw [integral_add quiet after, live, ← integral_add quiet before]
  apply integral_congr_ae
  filter_upwards with x
  ring

/-- At this ordinary cell the central edge has zero first derivative.
Five equal edges meet each equally driven pole. A fixed-volume tangent
therefore kills their remaining length derivative and every area price. -/
theorem fixed_native_volume (vL aL Ls Lb bdot η : ℝ) (responsive : vL ≠ 0)
    (volume : 2*vL*(Ls+Lb*bdot)=0) :
    Ls+Lb*bdot=0 ∧
    0 < 2*Real.log 3 + η*(2*aL*(Ls+Lb*bdot)) := by
  have zero : Ls+Lb*bdot=0 :=
    (mul_eq_zero.mp volume).resolve_left (mul_ne_zero (by norm_num) responsive)
  exact ⟨zero, by rw [zero]; simpa using (Real.log_pos (show (1:ℝ)<3 by norm_num))⟩

end MamenasVisser.OrdinaryMatter

assert_no_sorry MamenasVisser.OrdinaryMatter.sector_modular
assert_no_sorry MamenasVisser.OrdinaryMatter.identical_sector_ledger
assert_no_sorry MamenasVisser.OrdinaryMatter.area_floor
assert_no_sorry MamenasVisser.OrdinaryMatter.phase_branch
assert_no_sorry MamenasVisser.OrdinaryMatter.units_force_scalar
assert_no_sorry MamenasVisser.OrdinaryMatter.spin_units
assert_no_sorry MamenasVisser.OrdinaryMatter.commutant_is_scalar
assert_no_sorry MamenasVisser.OrdinaryMatter.stationary_booking
assert_no_sorry MamenasVisser.OrdinaryMatter.fixed_native_volume
assert_no_sorry OPH.EinsteinBranch.Quantitative.small_ball_tensor_bound
