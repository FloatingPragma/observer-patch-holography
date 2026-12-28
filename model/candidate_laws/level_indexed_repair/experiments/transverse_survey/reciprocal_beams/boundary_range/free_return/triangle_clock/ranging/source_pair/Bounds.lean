import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Data.Real.Sqrt
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic

namespace OPH.SourcePairArea

/-- The eight signed pair differences are odd area minus even area, in eta
units. The exceptional pair is 1503/11 minus 1503/10. Its odd branch has
a whole-face area cap, and its even branch has nonnegative physical area. -/
theorem exceptional_bound (oddArea evenArea K : ℝ)
    (cap : oddArea ≤ K*Real.sqrt 3/16) (hn : 0 ≤ evenArea) :
    oddArea-evenArea ≤ K*Real.sqrt 3/16 := by linarith

/-- Independent of how the area is read: seven other pairs must carry the
portion of the entropy-required contrast that the exceptional pair cannot. -/
theorem some_other_pair (d : Fin 7 → ℝ) (exceptional K : ℝ)
    (entropy : exceptional + ∑ i, d i = 4*Real.log 3)
    (cap : exceptional ≤ K*Real.sqrt 3/16) :
    ∃ i, (4*Real.log 3-K*Real.sqrt 3/16)/7 ≤ d i := by
  by_contra! h
  have hs := Finset.sum_lt_sum_of_nonempty
    (s := (Finset.univ : Finset (Fin 7))) Finset.univ_nonempty
    (fun i _ => h i)
  simp only [Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul,
    Nat.cast_ofNat] at hs
  linarith

/-- A common reader of just the six times makes all other pair differences
zero. The cap therefore sets a minimum for the common calibration K. -/
theorem six_readings_floor (d : Fin 7 → ℝ) (exceptional K : ℝ)
    (entropy : exceptional + ∑ i, d i = 4*Real.log 3)
    (cap : exceptional ≤ K*Real.sqrt 3/16) (same : ∀ i, d i = 0) :
    64*Real.log 3/Real.sqrt 3 ≤ K := by
  simp [same] at entropy
  apply (div_le_iff₀ (Real.sqrt_pos.2 (by norm_num : (0:ℝ)<3))).2
  linarith

/-- At the illustrative calibration that fitted the two equilateral rulers,
at least one timing-indistinguishable pair must differ by this much in eta units. -/
theorem illustrative_floor (d : Fin 7 → ℝ) (exceptional : ℝ)
    (entropy : exceptional + ∑ i, d i = 4*Real.log 3)
    (cap : exceptional ≤ (8*Real.sqrt 3*Real.log 3)*Real.sqrt 3/16) :
    ∃ i, 5*Real.log 3/14 ≤ d i := by
  obtain ⟨i, hi⟩ := some_other_pair d exceptional _ entropy cap
  refine ⟨i, ?_⟩
  have hs := Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 3)
  have hprod : (8*Real.sqrt 3*Real.log 3)*Real.sqrt 3/16 = 3*Real.log 3/2 := by
    calc
      _ = (Real.sqrt 3)^2*Real.log 3/2 := by ring
      _ = _ := by rw [hs]
  rw [hprod] at hi
  linarith

end OPH.SourcePairArea
