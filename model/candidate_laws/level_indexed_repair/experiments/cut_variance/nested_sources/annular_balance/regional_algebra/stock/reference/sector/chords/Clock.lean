import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace OPH.ChordClocks

/-- ti is the caller span at i, wj the wait of j in that trial. tj and wi
are the analogous measurements in the trial with callers exchanged. h is the
sum of both propagation legs in arbitrary common comparison units. -/
theorem reciprocal (qi qj h ti tj wi wj : ℝ) (hi : 0 < qi) (hj : 0 < qj)
    (send_i : ti = qi*h+(qi/qj)*wj) (send_j : tj = qj*h+(qj/qi)*wi) :
    qj*(ti+wi) = qi*(tj+wj) ∧
    ti*tj-wi*wj = (qi*h)*(tj+wj) ∧ ti*tj-wi*wj = (qj*h)*(ti+wi) := by
  rw [send_i,send_j]
  constructor
  · field_simp
    ring
  constructor <;> field_simp <;> ring

/-- Gain and the caller's corrected travel duration are identifiable where
the reciprocal sum has positive support. Positive travel is independently
equivalent to a strict determinant test at that pair. -/
theorem recover_pair (qi qj h ti tj wi wj : ℝ) (hi : 0 < qi) (hj : 0 < qj)
    (send_i : ti = qi*h+(qi/qj)*wj) (send_j : tj = qj*h+(qj/qi)*wi)
    (supported : 0 < tj+wj) :
    (ti+wi)/(tj+wj) = qi/qj ∧
    (ti*tj-wi*wj)/(tj+wj) = qi*h ∧ (0 < ti*tj-wi*wj ↔ 0 < h) := by
  obtain ⟨g,d,_⟩ := reciprocal qi qj h ti tj wi wj hi hj send_i send_j
  refine ⟨(div_eq_div_iff supported.ne' hj.ne').mpr (by linarith), ?_, ?_⟩
  · exact (div_eq_iff supported.ne').mpr d
  · rw [d, mul_pos_iff_of_pos_right supported, mul_pos_iff_of_pos_left hi]

/-- Conversely, the two exact, positive reciprocal readings admit a pair
fit whenever both sums and the determinant are positive. Set qj=1. -/
theorem pair_fit (ti tj wi wj : ℝ) (ni : 0 < ti+wi) (nj : 0 < tj+wj)
    (pos : 0 < ti*tj-wi*wj) :
    ∃ qi h : ℝ, 0 < qi ∧ 0 < h ∧ ti = qi*h+qi*wj ∧ tj = h+wi/qi := by
  refine ⟨(ti+wi)/(tj+wj), (ti*tj-wi*wj)/(ti+wi), div_pos ni nj, div_pos pos ni, ?_, ?_⟩
  · field_simp
    ring
  · field_simp
    ring

/-- The measured ratios multiply to one. Conversely that one independent
cycle is sufficient for positive rates on a triangle, up to common units. -/
theorem triangle (ab bc ca : ℝ) (hab : 0 < ab) (hbc : 0 < bc) :
    ab*bc*ca = 1 ↔ ∃ qa qb qc : ℝ, 0 < qa ∧ 0 < qb ∧ 0 < qc ∧
      ab = qa/qb ∧ bc = qb/qc ∧ ca = qc/qa := by
  constructor
  · intro h
    refine ⟨ab*bc,bc,1,mul_pos hab hbc,hbc,by norm_num,?_,by simp,?_⟩
    · field_simp
    · exact (eq_div_iff (mul_pos hab hbc).ne').mpr (by linarith)
  · rintro ⟨qa,qb,qc,ha,hb,hc,rfl,rfl,rfl⟩
    field_simp

/-- A matched delay change at the mirror changes the caller's span by the
same duration on its independent clock. No elapsed-time origin enters. -/
theorem changed_wait (qi qj h t₀ t₁ w₀ w₁ : ℝ)
    (before : t₀ = qi*h+(qi/qj)*w₀) (after : t₁ = qi*h+(qi/qj)*w₁) :
    t₁-t₀ = (qi/qj)*(w₁-w₀) := by rw [before,after]; ring

/-- Necessary linear feasibility constraints when each raw interval can vary
within a quantization bracket. ui and uj are inverse tick rates, and a
single h must serve both orientations on the matched pair. -/
theorem travel_window (ui uj h t w tl th wl wh : ℝ) (hi : 0 ≤ ui) (hj : 0 ≤ uj)
    (travel : h = ui*t-uj*w) (tlo : tl ≤ t) (thi : t ≤ th)
    (wlo : wl ≤ w) (whi : w ≤ wh) :
    ui*tl-uj*wh ≤ h ∧ h ≤ ui*th-uj*wl := by
  rw [travel]
  constructor
  · exact sub_le_sub (mul_le_mul_of_nonneg_left tlo hi) (mul_le_mul_of_nonneg_left whi hj)
  · exact sub_le_sub (mul_le_mul_of_nonneg_left thi hi) (mul_le_mul_of_nonneg_left wlo hj)

assert_no_sorry reciprocal
assert_no_sorry recover_pair
assert_no_sorry pair_fit
assert_no_sorry triangle
assert_no_sorry changed_wait
assert_no_sorry travel_window
end OPH.ChordClocks
