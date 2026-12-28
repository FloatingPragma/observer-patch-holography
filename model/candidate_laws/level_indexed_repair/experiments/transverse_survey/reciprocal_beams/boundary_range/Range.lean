import Mathlib.Analysis.Convex.StrictConvexBetween
import Mathlib.Analysis.InnerProductSpace.Convex
import Mathlib.Analysis.InnerProductSpace.PiL2
import Mathlib.Data.Nat.Dist
import Mathlib.Tactic.Abel
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum

namespace OPH.BoundaryRange

open scoped InnerProductSpace
abbrev E := EuclideanSpace ℝ (Fin 3)

inductive Gate where
  | nine | eleven | six | thirteen | twentyEight | fortySeven | fiftyOne
  deriving DecidableEq

def site : Gate → ℕ
  | .nine | .eleven => 4
  | .six => 3
  | .thirteen => 2
  | .twentyEight => 1
  | .fortySeven | .fiftyOne => 0

/-- On distinct terminals, the boundary response distance. -/
def rangeClass (i j : Gate) : ℕ := 2 + Nat.dist (site i) (site j)

private theorem orth_of_bisectors {a b x y : E}
    (hx : dist a x = dist b x) (hy : dist a y = dist b y) :
    ⟪a-b, x-y⟫_ℝ = 0 := by
  have h := congrArg (fun t : ℝ => t^2) hx
  have k := congrArg (fun t : ℝ => t^2) hy
  simp only [dist_eq_norm, norm_sub_sq_real] at h k
  simp only [inner_sub_left, inner_sub_right]
  linarith

/-- A nonzero orthogonal triple exhausts the three available dimensions. -/
private theorem fourth_zero (a b c d : E)
    (ha : a ≠ 0) (hb : b ≠ 0) (hc : c ≠ 0)
    (hab : ⟪a,b⟫_ℝ = 0) (hac : ⟪a,c⟫_ℝ = 0) (had : ⟪a,d⟫_ℝ = 0)
    (hbc : ⟪b,c⟫_ℝ = 0) (hbd : ⟪b,d⟫_ℝ = 0) (hcd : ⟪c,d⟫_ℝ = 0) : d = 0 := by
  by_contra hd
  let v : Fin 4 → E := ![a,b,c,d]
  have hn (i : Fin 4) : v i ≠ 0 := by
    fin_cases i <;> simp_all [v]
  have ho : Pairwise (fun i j => ⟪v i,v j⟫_ℝ = 0) := by
    intro i j h
    fin_cases i <;> fin_cases j <;> simp_all [v,real_inner_comm]
  have dim := (linearIndependent_of_ne_zero_of_inner_eq_zero hn ho).fintype_card_le_finrank
  norm_num at dim

open Gate

/-- No one scalar calibration of distinct-terminal range classes realizes an
exact simultaneous Euclidean 3-space embedding. Only the two positivity
premises used below are necessary; even a nonmonotone calibration is covered. -/
theorem no_euclidean_calibration (p : Gate → E) (f : ℕ → ℝ)
    (pos2 : 0 < f 2) (pos4 : 0 < f 4)
    (h : ∀ i j, i ≠ j → dist (p i) (p j) = f (rangeClass i j)) : False := by
  have high (x : Gate) (a : nine ≠ x) (b : eleven ≠ x) :
      dist (p nine) (p x) = dist (p eleven) (p x) :=
    (h nine x a).trans (h eleven x b).symm
  have low (x : Gate) (a : fortySeven ≠ x) (b : fiftyOne ≠ x) :
      dist (p fortySeven) (p x) = dist (p fiftyOne) (p x) :=
    (h fortySeven x a).trans (h fiftyOne x b).symm
  have x9 : p nine ≠ p eleven := dist_pos.mp ((h nine eleven (by decide)).symm ▸ pos2)
  have x47 : p fortySeven ≠ p fiftyOne := dist_pos.mp ((h fortySeven fiftyOne (by decide)).symm ▸ pos2)
  have x6 : p six ≠ p twentyEight := dist_pos.mp ((h six twentyEight (by decide)).symm ▸ pos4)
  have s : dist (p six) (p thirteen) = f 3 := h six thirteen (by decide)
  have t : dist (p twentyEight) (p thirteen) = f 3 := h twentyEight thirteen (by decide)
  let d := (p six-p thirteen)+(p twentyEight-p thirteen)
  have perp (a b : Gate)
      (hs : dist (p a) (p six) = dist (p b) (p six))
      (ht : dist (p a) (p twentyEight) = dist (p b) (p twentyEight))
      (hm : dist (p a) (p thirteen) = dist (p b) (p thirteen)) :
      ⟪p a-p b, d⟫_ℝ = 0 := by
    simp only [d, inner_add_right, orth_of_bisectors hs hm, orth_of_bisectors ht hm, add_zero]
  have mid : d = 0 := by
    apply fourth_zero (p nine-p eleven) (p fortySeven-p fiftyOne) (p six-p twentyEight) d
        (sub_ne_zero.mpr x9) (sub_ne_zero.mpr x47) (sub_ne_zero.mpr x6)
    · apply orth_of_bisectors <;> apply high <;> decide
    · apply orth_of_bisectors <;> apply high <;> decide
    · apply perp <;> apply high <;> decide
    · apply orth_of_bisectors <;> apply low <;> decide
    · apply perp <;> apply low <;> decide
    · rw [show p six-p twentyEight = (p six-p thirteen)-(p twentyEight-p thirteen) by abel]
      rw [real_inner_comm]
      apply (real_inner_add_sub_eq_zero_iff _ _).2
      simp only [← dist_eq_norm, s, t]
  have opp : p twentyEight-p thirteen = -(p six-p thirteen) := by
    exact eq_neg_of_add_eq_zero_right mid
  have span : dist (p six) (p twentyEight) = 2 * f 3 := by
    rw [dist_eq_norm, show p six-p twentyEight = (p six-p thirteen)-(p twentyEight-p thirteen) by abel,
        opp, sub_neg_eq_add, ← two_smul ℝ, norm_smul, ← dist_eq_norm, s]
    norm_num
  have d4 : f 4 = 2 * f 3 := (h six twentyEight (by decide)).symm.trans span
  have reflected (x : Gate)
      (sx : dist (p six) (p x) = f 3) (mx : dist (p thirteen) (p x) = f 4) :
      (Equiv.pointReflection (p six)) (p thirteen) = p x := by
    have midx : p six = midpoint ℝ (p thirteen) (p x) := by
      apply eq_midpoint_of_dist_eq_half
      · rw [dist_comm, s, mx, d4]; ring
      · rw [sx, mx, d4]; ring
    rw [midx, Equiv.pointReflection_midpoint_left]
  exact x9 ((reflected nine (h six nine (by decide)) (h thirteen nine (by decide))).symm.trans
    (reflected eleven (h six eleven (by decide)) (h thirteen eleven (by decide))))

end OPH.BoundaryRange
