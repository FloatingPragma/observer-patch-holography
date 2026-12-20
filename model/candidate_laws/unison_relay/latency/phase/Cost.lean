import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-!
The hypotheses are the eligible branch probabilities and the two
field intervals from the observer comparison. This file does not
derive the detector calibration or a physical energy conservation law.
-/
namespace UnisonRelay.Latency.Cost

/-- Conditional on singles, the first receiver wins with probability
one half and the second with one quarter. Mixing the two orders by
the probability of the plus sign at home 4. -/
theorem destinations (p : ℝ) :
    (1-p)*(1/2)+p*(1/4) = 1/2-p/4 ∧
    (1-p)*(1/4)+p*(1/2) = 1/4+p/4 ∧
    (1/2-p/4)+(1/4+p/4) = 3/4 := by
  constructor
  · ring
  constructor <;> ring

/-- The conditional three-outcome entropy, or any additive function
of the three probabilities, is unchanged by the switch. -/
theorem same_entropy (f : ℝ → ℝ) :
    f (1/2) + f (1/4) + f (1/4) =
    f (1/4) + f (1/2) + f (1/4) := by
  rw [add_comm (f (1/2)) (f (1/4))]

/-- The two central transfers have equal squared norm. Dropping
unchanged terms in the field kinetic difference gives this expression. -/
theorem kinetic (e₄ e₈ : ℝ) :
    (e₄^2+(e₈-1)^2-((e₄-1)^2+e₈^2))/12 = (e₄-e₈)/6 := by
  ring

/-- Two observed switches. Any payment assigning the same difference
to both leaves an absolute discrepancy greater than 0.027 on one. -/
theorem constant_payment (low high pay : ℝ)
    (a : low ≤ 364511/1000000) (b : 418529/1000000 ≤ high) :
    27/1000 < |low-pay| ∨ 27/1000 < |high-pay| := by
  by_contra! h
  have x := (abs_le.mp h.1).1
  have y := (abs_le.mp h.2).2
  linarith

/-- Give any deterministic price function the full pair of histories
at the centre and its neighbours through close three. Equal inputs
cannot price both reroutes within the stated precision. -/
theorem shared_prefix {History : Type} (price : History → ℝ)
    (x y : History) (same : x = y) (low high : ℝ)
    (a : low ≤ 399406/1000000) (b : 418529/1000000 ≤ high) :
    956/100000 < |low-price x| ∨ 956/100000 < |high-price y| := by
  subst y
  by_contra! h
  have p := (abs_le.mp h.1).1
  have q := (abs_le.mp h.2).2
  linarith

assert_no_sorry shared_prefix
assert_no_sorry destinations
assert_no_sorry same_entropy
assert_no_sorry kinetic
assert_no_sorry constant_payment

end UnisonRelay.Latency.Cost
