import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Util.AssertNoSorry

/-!
# Independent receiver periods in the late-switch comparison

A is home 1 and B is home 12. The first pair of readings is the
blocked experiment. The first remote change appears at close 5,
the first local change at close 3. Visibility in the arrival bin
is an assumption, giving a strict lower bound at close 4 and an
upper bound at close 3. Each transmitter and each receiver has its
own arbitrary additive shift. The other terms allow a separate
effect for each transmitter-receiver pair.

In the open experiment both local words can carry the opposite bit
by close 2, with the two bits independently varied after close 1.
All times below are hypotheses about an effective description of
the readings. The sender and receiver events must use the same
station assignments and causal travel bounds across experiments.
-/

namespace UnisonRelay.Latency.Transfer

/-- Subtract on each receiver's own clock. No common origins required.
The symbols ab, aa, bb, ba are minimum travel times. Each launch time
is absorbed into its arbitrary transmitter shift. -/
theorem crossed_bins
    {A₃ A₄ B₃ B₄ ab aa bb ba sendA sendB receiveA receiveB p q r s : ℝ}
    (farB : B₄ < sendA + ab + receiveB + p)
    (farA : A₄ < sendB + ba + receiveA + s)
    (nearA : sendA + aa + receiveA + q ≤ A₃)
    (nearB : sendB + bb + receiveB + r ≤ B₃) :
    (A₄ - A₃) + (B₄ - B₃) < ab + ba - aa - bb + (p + s - q - r) := by
  linarith

/-- Open trial. Each launch is after the sender's own first close.
In this comparison the same two arms can receive in one trial. -/
theorem paired_arrivals {A₁ A₂ B₁ B₂ ab ba : ℝ}
    (atB : A₁ + ab ≤ B₂)
    (atA : B₁ + ba ≤ A₂) :
    ab + ba ≤ (A₂ - A₁) + (B₂ - B₁) := by
  linarith

/-- The exact trade between a change of rate and a non-additive
response. Only a sum of two measured intervals needs to transfer. -/
theorem interaction_or_rate_change
    {A₁ A₂ B₁ B₂ A₃ A₄ B₃ B₄ ab aa bb ba sendA sendB receiveA receiveB
      p q r s : ℝ}
    (farB : B₄ < sendA + ab + receiveB + p)
    (farA : A₄ < sendB + ba + receiveA + s)
    (nearA : sendA + aa + receiveA + q ≤ A₃)
    (nearB : sendB + bb + receiveB + r ≤ B₃)
    (atB : A₁ + ab ≤ B₂)
    (atA : B₁ + ba ≤ A₂) :
    aa + bb < (p + s - q - r) +
      ((A₂ - A₁) + (B₂ - B₁) - ((A₄ - A₃) + (B₄ - B₃))) := by
  linarith [crossed_bins farB farA nearA nearB, paired_arrivals atB atA]

/-- Arbitrary fixed periods P and Q at the two receivers. The
open and blocked clocks may have different zeroes. The endpoint
shifts need only be stable within the blocked comparisons. -/
theorem unequal_periods
    {P Q A₁ B₁ A₃ B₃ ab aa bb ba sendA sendB receiveA receiveB p q r s : ℝ}
    (farB : B₃ + Q < sendA + ab + receiveB + p)
    (farA : A₃ + P < sendB + ba + receiveA + s)
    (nearA : sendA + aa + receiveA + q ≤ A₃)
    (nearB : sendB + bb + receiveB + r ≤ B₃)
    (atB : A₁ + ab ≤ B₁ + Q)
    (atA : B₁ + ba ≤ A₁ + P) :
    aa + bb < p + s - q - r := by
  linarith [interaction_or_rate_change farB farA nearA nearB atB atA]

theorem fixed_endpoint_delays_impossible
    {P Q A₁ B₁ A₃ B₃ ab aa bb ba sendA sendB receiveA receiveB : ℝ}
    (farB : B₃ + Q < sendA + ab + receiveB)
    (farA : A₃ + P < sendB + ba + receiveA)
    (nearA : sendA + aa + receiveA ≤ A₃)
    (nearB : sendB + bb + receiveB ≤ B₃)
    (atB : A₁ + ab ≤ B₁ + Q)
    (atA : B₁ + ba ≤ A₁ + P)
    (localA : 0 ≤ aa) (localB : 0 ≤ bb) : False := by
  have bound := unequal_periods (p := 0) (q := 0) (r := 0) (s := 0)
    (by simpa using farB : B₃ + Q < sendA + ab + receiveB + 0)
    (by simpa using farA : A₃ + P < sendB + ba + receiveA + 0)
    (by simpa using nearA : sendA + aa + receiveA + 0 ≤ A₃)
    (by simpa using nearB : sendB + bb + receiveB + 0 ≤ B₃)
    atB atA
  linarith

/-- Control on the timing inequalities alone. Take the same numbers
in each direction. Blocked clocks tick at unit periods, signals launch
at 2 and visibility waits a half period. The open clocks instead take
two time units from first close at 1 to second close at 3. -/
theorem rate_change_example :
    ∃ far near delay : ℝ, 0 < near ∧ near < far ∧ 0 ≤ delay ∧
      (4 < 2 + far + delay ∧ 2 + far + delay ≤ 5) ∧
      (2 < 2 + near + delay ∧ 2 + near + delay ≤ 3) ∧
      1 + far ≤ 3 := by
  exact ⟨7/4, 1/4, 1/2, by norm_num⟩

assert_no_sorry crossed_bins
assert_no_sorry paired_arrivals
assert_no_sorry interaction_or_rate_change
assert_no_sorry unequal_periods
assert_no_sorry fixed_endpoint_delays_impossible
assert_no_sorry rate_change_example

end UnisonRelay.Latency.Transfer
