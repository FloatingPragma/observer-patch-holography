import Mathlib.Tactic

namespace ObserverEcho

/-- Elapsed time on the two message legs in the caller's chosen calendar. -/
def transit (sent heard replied returned : ℝ) : ℝ :=
  (heard - sent) + (returned - replied)

/-- Reading each event only within its causal brackets gives sharp bounds on
the sum. The two explicit endpoint calendars attain them under weak ordering. -/
theorem bracket_transit
    {s r q f ls us lr ur lq uq : ℝ}
    (hs : s ∈ Set.Icc ls us) (hr : r ∈ Set.Icc lr ur) (hq : q ∈ Set.Icc lq uq)
    (hsr : s ≤ r) (hrq : r ≤ q) :
    max 0 (lr - us) + f - uq ≤ transit s r q f ∧
      transit s r q f ≤ f - ls - max 0 (lq - ur) := by
  have h₁ := max_le (sub_nonneg.mpr hsr) (sub_le_sub hr.1 hs.2)
  have h₂ := max_le (sub_nonneg.mpr hrq) (sub_le_sub hq.1 hr.2)
  unfold transit
  constructor <;> linarith [hq.2, hs.1]

theorem endpoints (ls us lr ur lq uq f : ℝ) :
    transit us (max us lr) uq f = max 0 (lr-us) + f - uq ∧
    transit ls ur (max ur lq) f = f - ls - max 0 (lq-ur) := by
  unfold transit
  constructor <;> simp only [max_def] <;> split_ifs <;> linarith

/-- A proper-time interpretation of two paid legs needs calibration. The
subtick issue times in this example admit equal legs on both preparations. -/
theorem equal_legs :
    transit (1971+1/4) (1971+3/4) (1973+1/2) 1974 = 1 ∧
    transit (1971+1/4) (1971+3/4) (1972+1/2) 1973 = 1 := by
  norm_num [transit]

end ObserverEcho
