import Mathlib.Tactic

namespace OPH.MamenasVisser.CollectiveBlockClocks

/-- An independently read exposure belongs to the frequency measurement. -/
theorem normalized_frequency_interval (phase duration pl ph tl th : ℝ)
    (p : pl ≤ phase ∧ phase ≤ ph) (t : tl ≤ duration ∧ duration ≤ th)
    (positive : 0 < tl) (phasePositive : 0 ≤ pl) :
    pl / th ≤ phase / duration ∧ phase / duration ≤ ph / tl := by
  have hp : 0 < duration := lt_of_lt_of_le positive t.1
  have hth : 0 < th := lt_of_lt_of_le hp t.2
  exact ⟨div_le_div_of_nonneg_left phasePositive hp t.2 |>.trans
      (div_le_div_of_nonneg_right p.1 hp.le),
    (div_le_div_of_nonneg_right p.2 hp.le).trans
      (div_le_div_of_nonneg_left (phasePositive.trans (p.1.trans p.2)) positive t.1)⟩

/-- Equal records for a common positive duration preserve the sign of the
work imbalance when passing from phases to rates. -/
theorem common_time_preserves_signed_work (d a b time : ℝ)
    (ht : 0 < time) (need : d < a + b) :
    0 < a / time + b / time - d / time := by
  rw [← add_div, ← sub_div]
  exact div_pos (sub_pos.mpr need) ht

/-- A separately altered clock can enforce a rate coincidence on a pair
of phases. That equality then uses its independently testable time scale. -/
theorem rescale_clear_pair (drop a b : ℝ)
    (hd : drop ≠ 0) (sum : a + b ≠ 0) :
    (a + b) / ((a + b) / drop) = drop := by
  field_simp

theorem joint_rate_work_nonzero (paid drop left right lo : ℝ)
    (ledger : drop + paid = left + right)
    (measuredExcess : lo ≤ left + right - drop)
    (positive : 0 < lo) :
    0 < paid := by
  linarith

end OPH.MamenasVisser.CollectiveBlockClocks
