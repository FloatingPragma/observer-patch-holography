import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Conditional finite comparison at one reference. Rows choose U or U',
columns V or V'. The tables give slopes along the same preparation.
The entropy assignments and the physical interface rule are inputs. -/

namespace ReciprocalSeam.QUnion

abbrev Table := Bool → Bool → ℝ

noncomputable def M (f : Table) : ℝ :=
  (f false false - f false true - f true false + f true true) / 4

def alternating (x : ℝ) : Table := fun i j => if i = j then x else -x

def additive (u v : Bool → ℝ) (w : ℝ) : Table := fun i j => u i + v j + w

/-- The new interfaces with W can depend on either choice separately. -/
def withThird (a : Table) (u v : Bool → ℝ) (w : ℝ) : Table :=
  fun i j => a i j + additive u v w i j

def residual (s a v : Table) (η μ : ℝ) : Table :=
  fun i j => s i j + η * a i j - μ * v i j

theorem alternating_mix (x : ℝ) : M (alternating x) = x := by
  simp [M, alternating]
  ring

theorem volume_cancel (u v : Bool → ℝ) (w : ℝ) :
    M (additive u v w) = 0 := by unfold M additive; ring

theorem interface_cancel (a : Table) (u v : Bool → ℝ) (w : ℝ) :
    M (withThird a u v w) = M a := by unfold M withThird additive; ring

theorem residual_mix (s a v : Table) (η μ : ℝ) :
    M (residual s a v η μ) = M s + η * M a - μ * M v := by
  unfold M residual
  ring

/-- A different common volume multiplier for each set of four is allowed. -/
theorem residual_gap (a : Table) (u v : Bool → ℝ) (w : ℝ)
    (x y : Table) (hx : M x = 0) (hy : M y = 0) (p t η μ ν : ℝ) :
    M (residual (alternating p) a x η μ) -
    M (residual (alternating t) (withThird a u v w) y η ν) = p - t := by
  rw [residual_mix, residual_mix, alternating_mix, alternating_mix, interface_cancel,
    hx, hy]
  ring

theorem one_large {f g : Table} {δ : ℝ} (gap : M f - M g = δ) :
    ∃ i j, δ / 2 ≤ |f i j| ∨ δ / 2 ≤ |g i j| := by
  by_contra! h
  have upper (i j : Bool) := (abs_lt.mp (h i j).1).2
  have lower (i j : Bool) := (abs_lt.mp (h i j).1).1
  have upper' (i j : Bool) := (abs_lt.mp (h i j).2).2
  have lower' (i j : Bool) := (abs_lt.mp (h i j).2).1
  unfold M at gap
  linarith only [gap, upper false false, lower false true, lower true false,
    upper true true, lower' false false, upper' false true, upper' true false,
    lower' true true]

theorem log_gap : 0 < (Real.log 2 - Real.log 3 / 2) / 2 := by
  have h := Real.log_lt_log (show (0 : ℝ) < 3 by norm_num)
    (show (3 : ℝ) < 2 * 2 by norm_num)
  rw [Real.log_mul (by norm_num) (by norm_num)] at h
  linarith

/-- Thus at least one of the eight residuals is bounded away from zero.
The common area coefficient can even be zero or negative. -/
theorem eight_unions (a : Table) (u v : Bool → ℝ) (w : ℝ)
    (x y : Table) (hx : M x = 0) (hy : M y = 0) (η μ ν : ℝ) :
    let f := residual (alternating (Real.log 2)) a x η μ
    let g := residual (alternating (Real.log 3 / 2)) (withThird a u v w) y η ν
    let r := (Real.log 2 - Real.log 3 / 2) / 2
    (∃ i j, r ≤ |f i j| ∨ r ≤ |g i j|) ∧
      ¬ (∀ i j, f i j = 0 ∧ g i j = 0) := by
  have h := one_large (residual_gap a u v w x y hx hy
    (Real.log 2) (Real.log 3 / 2) η μ ν)
  refine ⟨h, ?_⟩
  intro all
  obtain ⟨i, j, b⟩ := h
  rw [(all i j).1, (all i j).2, abs_zero] at b
  exact (not_le.mpr log_gap) (b.elim id id)

/-! Three preparation directions, in cyclic order (01,12,20). For each
direction keep the two choices of the third holder separate. -/

def oriented (f : Table) (i j : Bool) : ℝ := if i = j then f i j else -f i j

noncomputable def avgMix (t : Bool → Table) : ℝ := (M (t false) + M (t true)) / 2

/-- Each triple may obey its own refinement. Only the bound on its sum
over three oriented derivatives enters the finite averaging step. -/
theorem cyclic_average (s : Fin 3 → Bool → Table) (b : ℝ)
    (bound : ∀ i j k, oriented (s 0 k) i j + oriented (s 1 i) j k +
      oriented (s 2 j) k i ≤ 3 * b) :
    avgMix (s 0) + avgMix (s 1) + avgMix (s 2) ≤ 3 * b := by
  have h₀ := bound false false false
  have h₁ := bound false false true
  have h₂ := bound false true false
  have h₃ := bound false true true
  have h₄ := bound true false false
  have h₅ := bound true false true
  have h₆ := bound true true false
  have h₇ := bound true true true
  simp [oriented] at h₀ h₁ h₂ h₃ h₄ h₅ h₆ h₇
  unfold avgMix M
  linarith only [h₀, h₁, h₂, h₃, h₄, h₅, h₆, h₇]

/-- One of the six comparisons is already large. Paired and triple volumes
have zero mixed slopes. Even the coefficients may vary between directions,
provided the area coefficient agrees within each comparison. -/
theorem aggregate_bound (s : Fin 3 → Bool → Table)
    (a x : Fin 3 → Table) (y : Fin 3 → Bool → Table)
    (u v : Fin 3 → Bool → Bool → ℝ) (w : Fin 3 → Bool → ℝ)
    (hx : ∀ i, M (x i) = 0) (hy : ∀ i k, M (y i k) = 0)
    (η μ : Fin 3 → ℝ) (ν : Fin 3 → Bool → ℝ)
    (bound : avgMix (s 0) + avgMix (s 1) + avgMix (s 2) ≤ 3 * (Real.log 3 / 2)) :
    let r := (Real.log 2 - Real.log 3 / 2) / 2
    ∃ i k m n,
      r ≤ |residual (alternating (Real.log 2)) (a i) (x i) (η i) (μ i) m n| ∨
      r ≤ |residual (s i k) (withThird (a i) (u i k) (v i k) (w i k))
        (y i k) (η i) (ν i k) m n| := by
  have low : ∃ i k, M (s i k) ≤ Real.log 3 / 2 := by
    by_contra! h
    unfold avgMix at bound
    linarith only [bound, h 0 false, h 0 true, h 1 false, h 1 true, h 2 false, h 2 true]
  obtain ⟨i, k, h⟩ := low
  have gap : M (residual (alternating (Real.log 2)) (a i) (x i) (η i) (μ i)) -
      M (residual (s i k) (withThird (a i) (u i k) (v i k) (w i k))
        (y i k) (η i) (ν i k)) = Real.log 2 - M (s i k) := by
    rw [residual_mix, residual_mix, alternating_mix, interface_cancel, hx, hy]
    ring
  obtain ⟨m, n, b⟩ := one_large gap
  have le : (Real.log 2 - Real.log 3 / 2) / 2 ≤ (Real.log 2 - M (s i k)) / 2 := by
    linarith only [h]
  exact ⟨i, k, m, n, b.imp (le.trans ·) (le.trans ·)⟩

assert_no_sorry cyclic_average
assert_no_sorry aggregate_bound
assert_no_sorry alternating_mix
assert_no_sorry volume_cancel
assert_no_sorry interface_cancel
assert_no_sorry residual_mix
assert_no_sorry residual_gap
assert_no_sorry one_large
assert_no_sorry log_gap
assert_no_sorry eight_unions
end ReciprocalSeam.QUnion
