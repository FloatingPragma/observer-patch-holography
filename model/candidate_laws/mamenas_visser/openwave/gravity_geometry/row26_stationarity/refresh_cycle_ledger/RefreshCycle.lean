import Mathlib.Tactic

namespace OPH.MamenasVisser.RefreshCycle

def occupied (bit : Bool) : ℤ := if bit then 1 else 0

def refreshed (work peer : Bool) : Bool := if peer then !work else work

def raised (work peer : Bool) : ℤ := occupied (!work && peer)

def lowered (work peer : Bool) : ℤ := occupied (work && peer)

/-- The first write loads the original bit. An incorrect reset can purchase a
new bit, release a bit, or leave a recorded residue. -/
theorem bit_ledger (work peer : Bool) :
    occupied work + raised work peer - lowered work peer =
      occupied (refreshed work peer) := by
  cases work <;> cases peer <;> decide

theorem addressed_copy_blanks_and_refunds (work : Bool) :
    refreshed work work = false ∧
      occupied work + raised work work - lowered work work = 0 := by
  cases work <;> decide

/-- A supplied dump and a reversible credit can leave the same terminal
working energy. The net work difference is exactly the heat deposited. -/
theorem heat_choice (input rewrite release residual : ℝ)
    (balance : input + rewrite - release = residual) :
    (input + rewrite) - residual = release := by
  linarith

theorem two_sinks_give_distinct_secants (workLow workHigh gap : ℝ)
    (volume : 0 < gap) (more : workLow < workHigh) :
    -(workHigh - workLow) / gap < 0 := by
  exact div_neg_of_neg_of_pos (by linarith) volume

/-- Equal observer histories cannot specify both complete work values for
two distinct compatible calibrations or reset completions. -/
theorem work_requires_a_distinguishing_record {Tape : Type} (readWork : Tape → ℝ)
    (a b : Tape) (same : a = b) (recover dump : ℝ)
    (different : recover ≠ dump)
    (first : readWork a = recover) (second : readWork b = dump) : False :=
  different (first.symm.trans ((congrArg readWork same).trans second))

end OPH.MamenasVisser.RefreshCycle
