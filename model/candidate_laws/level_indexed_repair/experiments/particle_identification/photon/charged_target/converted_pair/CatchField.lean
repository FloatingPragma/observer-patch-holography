import Mathlib

/-! Finite intensity tests on a real or realified complex amplitude space. -/
namespace OPH.CatchField
variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

theorem second_difference (b v : E) (k h : ℝ) :
    (k+h+‖b+v‖^2) + (k-h+‖b-v‖^2) - 2*(k+‖b‖^2) = 2*‖v‖^2 := by
  linarith [parallelogram_law_with_norm ℝ b v]

theorem flat_pair {b v : E} {k h : ℝ}
    (hp : k+h+‖b+v‖^2 = k+‖b‖^2) (hm : k-h+‖b-v‖^2 = k+‖b‖^2) :
    v = 0 := by
  have hz : ‖v‖^2 = 0 := by linarith [second_difference b v k h]
  exact norm_eq_zero.mp (by nlinarith)

/-- Each absolute intensity is within ε of a shared value. -/
theorem pair_resolution {b v : E} {k h t ε : ℝ}
    (hp : |k+h+‖b+v‖^2-t| ≤ ε) (hm : |k-h+‖b-v‖^2-t| ≤ ε)
    (hc : |k+‖b‖^2-t| ≤ ε) : ‖v‖^2 ≤ 2*ε := by
  linarith [(abs_le.mp hp).2, (abs_le.mp hm).2, (abs_le.mp hc).1,
            second_difference b v k h]

theorem three_incidents {b u v w : E} (sum : u+v+w=0) :
    ‖b+u‖^2+‖b+v‖^2+‖b+w‖^2-3*‖b‖^2 = ‖u‖^2+‖v‖^2+‖w‖^2 := by
  have h := congrArg (fun z : E => inner ℝ b z) sum
  simp only [inner_add_right, inner_zero_right] at h
  rw [norm_add_sq_real, norm_add_sq_real, norm_add_sq_real]
  linarith

theorem flat_incidents {b u v w : E} {a c d : ℝ} (sum : u+v+w=0)
    (linear : a+c+d=0) (p : a+‖b+u‖^2=‖b‖^2)
    (q : c+‖b+v‖^2=‖b‖^2) (r : d+‖b+w‖^2=‖b‖^2) :
    u=0 ∧ v=0 ∧ w=0 := by
  have h := three_incidents (b:=b) sum
  have total : ‖u‖^2+‖v‖^2+‖w‖^2=0 := by linarith
  refine ⟨norm_eq_zero.mp ?_, norm_eq_zero.mp ?_, norm_eq_zero.mp ?_⟩ <;>
    nlinarith [sq_nonneg ‖u‖, sq_nonneg ‖v‖, sq_nonneg ‖w‖]

end OPH.CatchField
