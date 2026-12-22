import Mathlib.Data.Complex.Basic
import Mathlib.Data.Matrix.Basis
import Mathlib.LinearAlgebra.Matrix.Trace
import Mathlib.Algebra.BigOperators.Fin
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring

namespace OPH.MamenasVisser.ColdCurrent

/-- Between different phase eigenvalues an intertwining matrix entry vanishes. -/
theorem different_eigenvalues_no_entry (a b entry : ℂ) (h : a ≠ b)
    (match_turns : a * entry = entry * b) : entry = 0 := by
  have hz : (a-b)*entry = 0 := by
    rw [sub_mul, match_turns, mul_comm entry b, sub_self]
  exact (mul_eq_zero.mp hz).resolve_left (sub_ne_zero.mpr h)

/-- A phase read between two levels is insensitive to the same unit
    phase on both levels. -/
theorem common_phase_blind (phase ground hot : ℂ) (h : phase.normSq = 1) :
    (phase * (ground+hot)).normSq = (ground+hot).normSq := by
  rw [Complex.normSq_mul, h, one_mul]

/-- In the two opposite quadrature settings a nonzero coherence that
    changes sign under the assigned colour turn cannot be invariant. -/
theorem relative_sign_excludes_invariant (coherence : ℂ) (hne : coherence ≠ 0) :
    -coherence ≠ coherence := by
  intro eq
  have hz : (2 : ℂ)*coherence = 0 := by
    calc
      2*coherence = coherence + coherence := two_mul _
      _ = -coherence + coherence := congrArg (fun z => z+coherence) eq.symm
      _ = 0 := neg_add_cancel _
  exact hne ((mul_eq_zero.mp hz).resolve_left two_ne_zero)

/-- The complex linear span of the colour generators and the identity
    contains every matrix unit. An invariant traceless operator therefore
    vanishes on one fundamental colour triplet. -/
theorem invariant_traceless_zero (T : Matrix (Fin 3) (Fin 3) ℂ)
    (trace_zero : T.trace = 0)
    (commutes : ∀ i j, Matrix.single i j (1 : ℂ) * T = T * Matrix.single i j 1) :
    T = 0 := by
  have off (i j : Fin 3) (hne : j ≠ i) : T i j = 0 := by
    have read := congrFun (congrFun (commutes i i) i) j
    rw [Matrix.single_mul_apply_same, Matrix.mul_single_apply_of_ne _ _ _ _ _ hne,
      one_mul] at read
    exact read
  have diag (i j : Fin 3) : T j j = T i i := by
    have read := congrFun (congrFun (commutes i j) i) j
    simpa only [Matrix.single_mul_apply_same, Matrix.mul_single_apply_same, one_mul, mul_one]
      using read
  have zero_first : T 0 0 = 0 := by
    have diagonal_sum : T 0 0 + T 1 1 + T 2 2 = 0 := by
      simpa only [Matrix.trace, Matrix.diag_apply, Fin.sum_univ_three, add_assoc] using trace_zero
    rw [diag 0 1, diag 0 2] at diagonal_sum
    linear_combination diagonal_sum / 3
  ext i j
  by_cases h : j = i
  · subst j
    simpa only [Matrix.zero_apply, diag 0 i] using zero_first
  · exact off i j h

/-- Common colour conjugation acts blockwise on spatial transitions.
    Any collection of traceless blocks has zero invariant part. The index
    can label pairs of spatial lanes as well as individual lanes. -/
theorem no_singlet_from_spatial_copies {Lane : Type*}
    (block : Lane → Matrix (Fin 3) (Fin 3) ℂ)
    (trace_zero : ∀ lane, (block lane).trace = 0)
    (commutes : ∀ lane i j,
      Matrix.single i j (1 : ℂ) * block lane = block lane * Matrix.single i j 1) :
    ∀ lane, block lane = 0 := by
  intro lane
  exact invariant_traceless_zero (block lane) (trace_zero lane) (commutes lane)

/-- A cold-null probe whose colour derivative couples to the cold ray
    excludes any nonzero output component of a rank-one transition. -/
theorem derivative_probe_excludes_rank_one (turnedColdRead outputComponent : ℂ)
    (colour_reads_cold : turnedColdRead ≠ 0) (nonzero_output : outputComponent ≠ 0) :
    (0 : ℂ) ≠ turnedColdRead * outputComponent :=
  (mul_ne_zero colour_reads_cold nonzero_output).symm

end OPH.MamenasVisser.ColdCurrent
