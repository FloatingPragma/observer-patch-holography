import Mathlib.Data.Real.Archimedean
import Mathlib.Algebra.Module.LinearMap.Defs
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Constant-step vacuum comparison on one mode of the proposed fan.
C maps spoke circulation to face flux and B = M₁⁻¹ Cᵀ M₂. The mode,
geometric bounds, admissibility of its initial data and identification
of one active write with one causal step are independent hypotheses.
Instability of a vacuum mode does not establish its excitation by a
particular measured current. -/

namespace Shuttle.Circulation.Step

/-- Reduce the full linear update to two amplitudes. For a positive
eigenvalue and nonzero z the flux direction C z is nonzero. -/
theorem reduce {U V : Type*} [AddCommGroup U] [Module ℝ U]
    [AddCommGroup V] [Module ℝ V] (C : U →ₗ[ℝ] V) (B : V →ₗ[ℝ] U)
    (z : U) (ρ d e h : ℝ) (mode : B (C z) = ρ • z) :
    (e+h) • C z = e • C z + C (h • z) ∧
    (h-d^2*ρ*(e+h)) • z = h • z - d^2 • B ((e+h) • C z) := by
  constructor
  · rw [map_smul, add_smul]
  · rw [map_smul, mode, smul_smul, smul_smul, sub_smul,
      show d^2*ρ*(e+h) = d^2*(e+h)*ρ by ring]

/-- Modal state starting from zero flux and one unit of spoke amplitude,
with x = d²ρ. No transfers or boundary driving. -/
noncomputable def orbit (x : ℝ) : ℕ → ℝ × ℝ
  | 0 => (0,1)
  | n+1 =>
    let (e,h) := orbit x n
    (e+h, h-x*(e+h))

noncomputable def signed (x : ℝ) (n : ℕ) : ℝ :=
  -((-1 : ℝ)^n) * (orbit x n).1

theorem recurrence (x : ℝ) (n : ℕ) :
    signed x (n+2) = (x-2)*signed x (n+1) - signed x n := by
  simp only [show n+2 = n+1+1 from rfl, signed, pow_succ, orbit]
  ring

/-- The threshold x = 4 is included. A repeated multiplier -1 admits
a linearly growing solution even though its modulus is one. -/
theorem growth (x : ℝ) (large : 4 ≤ x) (n : ℕ) :
    (n : ℝ) ≤ signed x n ∧ signed x n + 1 ≤ signed x (n+1) := by
  induction n with
  | zero => norm_num [signed, orbit]
  | succ n ih =>
    have pos : 0 ≤ signed x (n+1) := by linarith [Nat.cast_nonneg (α := ℝ) n]
    constructor
    · rw [Nat.cast_succ]
      linarith
    · rw [recurrence]
      linarith [mul_nonneg (sub_nonneg.mpr large) pos]

/-- Above threshold the signed amplitude grows at least geometrically. -/
theorem factor (x : ℝ) (large : 4 < x) (n : ℕ) :
    1 < x-3 ∧ (x-3)*signed x (n+1) ≤ signed x (n+2) := by
  rw [recurrence]
  constructor <;> linarith [(growth x large.le n).2]

theorem escape (x : ℝ) (large : 4 ≤ x) (budget : ℝ) :
    ∃ n : ℕ, budget < |(orbit x n).1| := by
  obtain ⟨n, hn⟩ := exists_nat_gt budget
  have h := (growth x large n).1
  have size : |signed x n| = |(orbit x n).1| := by simp [signed, abs_mul, abs_pow]
  exact ⟨n, hn.trans_le (h.trans ((le_abs_self _).trans_eq size))⟩

/-- Any all-data boundedness condition must in particular bound this orbit. -/
theorem necessary (d ρ : ℝ)
    (stable : ∃ b : ℝ, ∀ n : ℕ, |(orbit (d^2*ρ) n).1| ≤ b) :
    d^2*ρ < 4 := by
  obtain ⟨b, hb⟩ := stable
  by_contra! large
  obtain ⟨n, hn⟩ := escape _ large b
  exact hn.not_ge (hb n)

/-- Any travelled chord is a lower bound on a causal conformal step.
Use the same spatial units for length and the spectral operator. -/
theorem incompatible (d ρ L : ℝ) (pos : 0 ≤ L) (spectral : 0 ≤ ρ)
    (causal : L ≤ d) (conflict : 4 ≤ L^2*ρ) :
    ¬ ∃ b : ℝ, ∀ n : ℕ, |(orbit (d^2*ρ) n).1| ≤ b := by
  intro stable
  exact (necessary d ρ stable).not_ge
    (conflict.trans (mul_le_mul_of_nonneg_right (pow_le_pow_left₀ pos causal 2) spectral))

/-- Conservative rational bounds for the L1 triangle centroid comparison.
The mesh and Rayleigh quotient checks are external to this implication. -/
theorem centroid (d ρ L : ℝ) (distance : 324/1000 ≤ L) (mode : 39 ≤ ρ)
    (causal : L ≤ d) : 4 < d^2*ρ := by
  have h : 324/1000 ≤ d := distance.trans causal
  have square := pow_le_pow_left₀ (by norm_num : (0 : ℝ) ≤ 324/1000) h 2
  linarith [mul_le_mul_of_nonneg_left mode (sq_nonneg d)]

assert_no_sorry reduce
assert_no_sorry recurrence
assert_no_sorry growth
assert_no_sorry factor
assert_no_sorry escape
assert_no_sorry necessary
assert_no_sorry incompatible
assert_no_sorry centroid
#print axioms reduce
#print axioms incompatible
#print axioms centroid

end Shuttle.Circulation.Step
