import Mathlib

namespace OPH.MamenasVisser.HeraldedTransport

/-- An arbitrary common analyzer row at two sites probes a symmetric tensor.
    Its entire amplitude vanishes in the negative SWAP output. -/
theorem common_analyzer_zero {I : Type*} [Fintype I] (f : I → ℂ) (v : I → I → ℂ)
    (anti : ∀ i j, v i j = -v j i) :
    (∑ i, ∑ j, f i * f j * v i j) = 0 := by
  have flip : (∑ i, ∑ j, f i * f j * v i j) =
      ∑ i, ∑ j, f i * f j * v j i := by
    rw [Finset.sum_comm]
    apply Finset.sum_congr rfl
    intro i _
    apply Finset.sum_congr rfl
    intro j _
    ring
  have neg : (∑ i, ∑ j, f i * f j * v j i) =
      -(∑ i, ∑ j, f i * f j * v i j) := by
    simp only [← Finset.sum_neg_distrib]
    apply Finset.sum_congr rfl
    intro i _
    apply Finset.sum_congr rfl
    intro j _
    rw [anti j i, mul_neg]
  have h := flip.trans neg
  linear_combination (1/2 : ℂ) * h

/-- Independent sign convention: this reads the two identical sector and
orbital labels directly in a common basis after the same local rotation. -/
theorem unit_of_agreed_labels (v : (Fin 2 × Fin 3) → (Fin 2 × Fin 3) → ℂ)
    (anti : ∀ i j, v i j = -v j i) (s t : Fin 2) (j : Fin 3)
    (occurs : v (s,j) (t,j) ≠ 0) : s.val+t.val=1 := by
  have distinct : s ≠ t := by
    intro e
    subst t
    apply occurs
    linear_combination (1/2 : ℂ) * anti (s,j) (s,j)
  have hs := s.isLt
  have ht := t.isLt
  have vals : s.val ≠ t.val := fun he => distinct (Fin.ext he)
  omega

/-- The left and right coupled charges use the same two independent sector
calibrations. Subtract each empty host before adding. -/
theorem calibrated_unit (clear marked : ℝ) (left right : ℕ) (h : left+right=1) :
    left*(marked-clear)+right*(marked-clear)=marked-clear := by
  have h' : (left : ℝ) + (right : ℝ) = 1 := by exact_mod_cast h
  rw [← add_mul, h', one_mul]

theorem no_static_half (n : ℕ) : 2*n ≠ 1 := by omega

/-- One full material mark can spend one of two equal slots on each side. -/
theorem crossing_two_half_impulses : ((1:ℝ)+0)/2 = 1/2 ∧ ((0:ℝ)+1)/2 = 1/2 := by norm_num

/-- A continuous lift for the specified electric phase exp(2π i g n t).
    The integer and the primitive electrical coupling are separate inputs. -/
theorem electrical_lift_change (gain n : ℝ) :
    (gain*n*1)-(gain*n*0)=gain*n := by ring

theorem gauss_neutrality_allows_half : (1/2 : ℝ) + (-1/2) = 0 := by norm_num

end OPH.MamenasVisser.HeraldedTransport
