import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.Order.Ring.Basic
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-!
# Local bits on the two-period Relay comparison

The inputs to these lemmas are the recorded rule and the distributional
hypotheses of SUPPORT.md. The graph counts and Gaussian tail enclosures are
checked separately in support.py. No theorem assumes a successful observation.
-/

namespace UnisonRelay.LocalReply

/-- First load after splitting in the frame of the first named home.
The high offer wins the odd unit. -/
def first (a b : ℕ) (high : Bool) : ℕ :=
  (a+b)/2 + if high then (a+b)%2 else 0

/-- Without a vacancy the split never creates one. Against a vacancy
a single can pass it or hold it. A double removes it regardless of offers. -/
theorem contact :
    (∀ a b : Fin 3, ∀ high : Bool, a.val ≠ 0 → b.val ≠ 0 →
      first a.val b.val high ≠ 0 ∧ first b.val a.val (!high) ≠ 0) ∧
    (first 0 1 false = 0 ∧ first 1 0 true = 1) ∧
    (first 0 1 true = 1 ∧ first 1 0 false = 0) ∧
    (first 2 1 true = 2 ∧ first 1 2 false = 1) ∧
    (∀ high : Bool, first 0 2 high = 1 ∧ first 2 0 (!high) = 1) := by
  decide

/-- One sided control works for every common mean and positive scale. -/
theorem actuator {u d e : ℝ} (scale : 0 < d) (good : |e| < 12) :
    u + d*(-12) < u + d*e ∧ u + d*e < u + d*12 := by
  exact ⟨add_lt_add_right (mul_lt_mul_of_pos_left (abs_lt.mp good).1 scale) _,
    add_lt_add_right (mul_lt_mul_of_pos_left (abs_lt.mp good).2 scale) _⟩

/-- Signed central part of one oriented pentagon's force times step.
The arguments are the imaginary block traces in the chosen orientation. -/
noncomputable def term (a b : ℝ) : ℝ := (2*a-3*b)*2/25

theorem edge {a b c d : ℝ} (ha : |a| ≤ 3) (hb : |b| ≤ 2)
    (hc : |c| ≤ 3) (hd : |d| ≤ 2) :
    |term a b + term c d| ≤ 48/25 := by
  unfold term
  apply abs_le.mpr
  constructor <;> linarith [(abs_le.mp ha).1, (abs_le.mp ha).2,
    (abs_le.mp hb).1, (abs_le.mp hb).2, (abs_le.mp hc).1, (abs_le.mp hc).2,
    (abs_le.mp hd).1, (abs_le.mp hd).2]

/-- Both release contacts have their lower home single and higher
home vacant at the start of the relevant write, with no preceding
sign or earlier transfer on that edge along the specified route.
The signed force is subtracted at the electric kick. -/
theorem priorities {f g h e j : ℝ}
    (hf : |f| ≤ 48/25) (hg : |g| ≤ 48/25) (hh : |h| ≤ 48/25)
    (send : 121/50 < e) (reply : 217/50 < j) :
    0 < e - f - 1/2 ∧ 0 < j - g - h - 1/2 := by
  constructor <;> linarith [(abs_le.mp hf).2, (abs_le.mp hg).2, (abs_le.mp hh).2]

/-- Lexicographically descending endpoint ranks for edges with a common home. -/
def ahead (x y z : ℕ) : Prop :=
  max y z < max x y ∨ (max y z = max x y ∧ min y z < min x y)

theorem common_home (x y z : ℕ) : ahead x y z ↔ z < x := by
  unfold ahead
  simp only [max_def, min_def]
  split_ifs <;> omega

theorem chain (a b c d e : ℕ) :
    (ahead a b c ∧ ahead b c d ∧ ahead c d e) ↔
    (c < a ∧ e < c ∧ d < b) := by
  simp only [common_home]
  omega

/-- Frequencies of zero, one, two and three required holds, in the
three distinct types of rank blocks. The counts are external inputs. -/
theorem ballot_arithmetic :
    ((11 + 8/2 + 1/4)/120 : ℝ) * ((5 + 6/2 + 1/4)/24) = 671/15360 ∧
    ((11 + 8/2 + 1/4)/120 : ℝ)^2 * ((32 + 70/2 + 64/4 + 14/8)/720)
      = 420473/221184000 := by
  norm_num

/-- Under a coupling, if not triggered the outcomes coincide. If
triggered on a good atom the disabled arm cannot receive the vacancy.
The sufficient route ensures a positive response on a good atom.
For the outward leg take the trigger identically true. -/
theorem local_witness :
    ∀ r y₀ y₁ w bad : Bool,
    (r = false → y₀ = y₁) →
    (bad = false → r = true → y₀ = false) →
    (bad = false → w = true → r = true ∧ y₁ = true) →
    y₀.toNat + w.toNat ≤ y₁.toNat + 2*bad.toNat := by
  decide

/-- Push the original, possibly continuous, probability law onto the
finite joint partition of the five bits. The nonnegative weights need
no independence assumptions. No conditioning on reaching a detector. -/
theorem gap {ι : Type} [Fintype ι] (p : ι → ℝ) (nonneg : ∀ i, 0 ≤ p i)
    (r y₀ y₁ w bad : ι → Bool)
    (same : ∀ i, r i = false → y₀ i = y₁ i)
    (off : ∀ i, bad i = false → r i = true → y₀ i = false)
    (on : ∀ i, bad i = false → w i = true → r i = true ∧ y₁ i = true) :
    (∑ i, p i * (w i).toNat) - 2*(∑ i, p i * (bad i).toNat) ≤
    (∑ i, p i * (y₁ i).toNat) - (∑ i, p i * (y₀ i).toNat) := by
  have point (i : ι) :
      p i * (y₀ i).toNat + p i * (w i).toNat ≤
      p i * (y₁ i).toNat + 2 * (p i * (bad i).toNat) := by
    have t := local_witness (r i) (y₀ i) (y₁ i) (w i) (bad i) (same i) (off i) (on i)
    have h : ((y₀ i).toNat : ℝ) + (w i).toNat ≤ (y₁ i).toNat + 2 * (bad i).toNat := by
      exact_mod_cast t
    have a := mul_le_mul_of_nonneg_left h (nonneg i)
    rw [mul_add, mul_add] at a
    linarith
  have h := Finset.sum_le_sum (s := Finset.univ) (fun i _ => point i)
  rw [Finset.sum_add_distrib, Finset.sum_add_distrib, ← Finset.mul_sum] at h
  linarith

/-- Rational bounds checked against the analytic tail enclosures.
u,v are lower-ordered contact priority events, e is a one-sided
standard normal tail at 12. At most 18 peers with both tails.
The coupling inequality costs at most twice that union. -/
theorem floors {u v e : ℝ}
    (hu : 8117857 / 10^8 ≤ u) (hv : 611046 / 10^8 ≤ v) (he : e ≤ 2 / 10^33) :
    69263 / 10^10 < u*(671/15360)/2^9 - 72*e ∧
    79275 / 10^9 < u*(1/2)/2^9 - 72*e ∧
    28777 / 10^15 < u*v*(420473/221184000)/2^15 - 72*e ∧
    37844 / 10^13 < u*v*(1/4)/2^15 - 72*e := by
  have h := mul_le_mul hu hv (by norm_num) (by linarith)
  constructor
  · linarith
  constructor
  · linarith
  constructor <;> linarith

theorem equal_prior {p₀ p₁ δ : ℝ} (sep : δ < p₁ - p₀) :
    1/2 + δ/2 < ((1-p₀) + p₁)/2 := by linarith

assert_no_sorry contact
assert_no_sorry actuator
assert_no_sorry edge
assert_no_sorry priorities
assert_no_sorry common_home
assert_no_sorry chain
assert_no_sorry ballot_arithmetic
assert_no_sorry local_witness
assert_no_sorry gap
assert_no_sorry floors
assert_no_sorry equal_prior

end UnisonRelay.LocalReply
