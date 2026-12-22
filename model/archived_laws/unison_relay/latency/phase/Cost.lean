import Mathlib.Data.Real.Basic
import Mathlib.Algebra.BigOperators.Group.Finset.Basic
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

/-- A change at each home can depend on at most one of the two
interventions. Separate accounts for every home, even with different
functions, then predict the same phase contrast in both settings. -/
theorem additive {I History : Type} (homes : Finset I)
    (pay : I → History → ℝ) (x y u v : I → History)
    (separate : ∀ i ∈ homes, (x i = y i ∧ u i = v i) ∨ (x i = u i ∧ y i = v i)) :
    (∑ i ∈ homes, pay i (y i)) - (∑ i ∈ homes, pay i (x i)) =
    (∑ i ∈ homes, pay i (v i)) - (∑ i ∈ homes, pay i (u i)) := by
  rw [← Finset.sum_sub_distrib, ← Finset.sum_sub_distrib]
  apply Finset.sum_congr rfl
  intro i hi
  rcases separate i hi with ⟨h, k⟩ | ⟨h, k⟩
  · rw [h, k, sub_self, sub_self]
  · rw [h, k]

/-- Measured limits on a phase contrast force an error on at least
one individual history when fitting equal contrasts. -/
theorem four_errors (x y u v a b c d ε : ℝ)
    (equal : b-a = d-c) (gap : 4*ε < (y-x)-(v-u)) :
    ε < |x-a| ∨ ε < |y-b| ∨ ε < |u-c| ∨ ε < |v-d| := by
  by_contra! h
  linarith [(abs_le.mp h.1).1, (abs_le.mp h.2.1).2,
    (abs_le.mp h.2.2.1).2, (abs_le.mp h.2.2.2).1]

/-- Opening central levels a,b and levels after the common force
but before the current c,d on the two alternative exits. -/
theorem midpoint (a b c d : ℝ) :
    (-(b+d-1)+(a+c-1))/12 = ((a-b)/6 + (c-d)/6)/2 := by
  ring

assert_no_sorry additive
assert_no_sorry four_errors
assert_no_sorry midpoint
assert_no_sorry shared_prefix
assert_no_sorry destinations
assert_no_sorry same_entropy
assert_no_sorry kinetic
assert_no_sorry constant_payment

end UnisonRelay.Latency.Cost
