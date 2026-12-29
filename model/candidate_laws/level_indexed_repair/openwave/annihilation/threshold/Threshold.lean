import Mathlib.Data.Real.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Lean.Elab.Tactic.Omega

namespace OPH.ThresholdMultiplicity

/-- A cleared three-door rotor pays its report contact on payments
    p, p+3, p+6, ... . Define the count by the individual outgoing tickets. -/
def hits (p : ℕ) : ℕ → ℕ
  | 0 => 0
  | n+1 => hits p n + if n % 3 + 1 = p then 1 else 0

theorem count_hits (p n : ℕ) (hp : 1 ≤ p) (hp' : p ≤ 3) :
    hits p n = (n+3-p)/3 := by
  induction n with
  | zero => simp only [hits]; omega
  | succ n ih =>
    simp only [hits, ih]
    split <;> omega

/-- A single rotor's k+1-st report has an exact required input dose. -/
theorem at_least (p n k : ℕ) (hp : 1 ≤ p) (hp' : p ≤ 3) :
    k+1 ≤ hits p n ↔ p+3*k ≤ n := by
  rw [count_hits p n hp hp', Nat.le_div_iff_mul_le (by decide : 0 < 3)]
  omega

/-- The downstream rotor's k+1-st report occurs at the given input dose.
    This holds for any number of deposits previously pooled before payout. -/
theorem cascade (a b n k : ℕ) (ha : 1 ≤ a) (ha' : a ≤ 3)
    (hb : 1 ≤ b) (hb' : b ≤ 3) :
    k+1 ≤ hits b (hits a n) ↔ a+3*(b-1)+9*k ≤ n := by
  rw [at_least b (hits a n) k hb hb']
  have splitDose : b+3*k = (b-1+3*k)+1 := by omega
  rw [splitDose, at_least a n (b-1+3*k) ha ha']
  omega

/-- With finite matched enrollment, neighbouring survival fractions give the
    probability mass at one count even if the largest enrollment is unknown.
    The algebra also holds for unnormalized exposure weights. -/
theorem difference_of_tails {ι : Type*} (s : Finset ι) (w : ι → ℝ)
    (dose : ι → ℕ) (n : ℕ) :
    (∑ i ∈ s, if dose i = n then w i else 0) =
      (∑ i ∈ s, if n ≤ dose i then w i else 0) -
      (∑ i ∈ s, if n+1 ≤ dose i then w i else 0) := by
  rw [← Finset.sum_sub_distrib]
  apply Finset.sum_congr rfl
  intro i hi
  rcases lt_trichotomy (dose i) n with less | equal | greater
  · simp [Nat.ne_of_lt less, Nat.not_le_of_lt less,
          show ¬ n+1 ≤ dose i by omega]
  · simp [equal]
  · simp [Nat.ne_of_gt greater, Nat.le_of_lt greater, show n+1 ≤ dose i by omega]

/-- The late observer retains only whether there was any downstream report. -/
def observed {ι : Type*} (s : Finset ι) (w : ι → ℝ) (dose : ι → ℕ) (a b : ℕ) : ℝ :=
  ∑ i ∈ s, if 1 ≤ hits b (hits a (dose i)) then w i else 0

theorem observed_tail {ι : Type*} (s : Finset ι) (w : ι → ℝ) (dose : ι → ℕ)
    {a b : ℕ} (ha : 1 ≤ a) (ha' : a ≤ 3) (hb : 1 ≤ b) (hb' : b ≤ 3) :
    observed s w dose a b = ∑ i ∈ s, if a+3*(b-1) ≤ dose i then w i else 0 := by
  unfold observed
  apply Finset.sum_congr rfl
  intro i hi
  have h := cascade a b (dose i) 0 ha ha' hb hb'
  simpa only [Nat.zero_add, Nat.mul_zero, Nat.add_zero] using
    (if_congr h rfl rfl :
     (if 0+1 ≤ hits b (hits a (dose i)) then w i else 0) =
       (if a+3*(b-1)+9*0 ≤ dose i then w i else 0))

theorem two_and_three {ι : Type*} (s : Finset ι) (w : ι → ℝ) (dose : ι → ℕ) :
    (∑ i ∈ s, if dose i = 2 then w i else 0) =
      observed s w dose 2 1 - observed s w dose 3 1 ∧
    (∑ i ∈ s, if dose i = 3 then w i else 0) =
      observed s w dose 3 1 - observed s w dose 1 2 := by
  rw [observed_tail s w dose (a := 2) (b := 1) (by decide) (by decide) (by decide) (by decide),
      observed_tail s w dose (a := 3) (b := 1) (by decide) (by decide) (by decide) (by decide),
      observed_tail s w dose (a := 1) (b := 2) (by decide) (by decide) (by decide) (by decide)]
  exact ⟨difference_of_tails s w dose 2, difference_of_tails s w dose 3⟩

/-- With the two gates continuing together, R j counts all return payments
    among the first j discharges downstream. A (j+1)-st discharge is enabled
    precisely when its j predecessors occurred and their refunds plus the
    original deposits can buy enough upstream issues to send j+1 forward. -/
def reachable (a n : ℕ) (R : ℕ → ℕ) : ℕ → Prop
  | 0 => True
  | j+1 => reachable a n R j ∧ j+1 ≤ hits a (n+R j)

/-- Every prefix is feasible at the final threshold: each intervening step
    needs three upstream payments and can supply at most one refund. -/
theorem feedback_reachable (a n k : ℕ) (R : ℕ → ℕ) (ha : 1 ≤ a) (ha' : a ≤ 3)
    (oneRefund : ∀ j, R (j+1) ≤ R j+1) :
    reachable a n R (k+1) ↔ a+3*k ≤ n+R k := by
  induction k with
  | zero => simp [reachable, at_least a (n+R 0) 0 ha ha']
  | succ k ih =>
    change (reachable a n R (k+1) ∧ k+1+1 ≤ hits a (n+R (k+1))) ↔ _
    rw [ih, at_least a (n+R (k+1)) (k+1) ha ha']
    have h := oneRefund k
    omega


/-- Seven pooled inputs force both staged counters to issue at least once.
    Their starting holdings are arbitrary natural numbers. -/
theorem seven_exposes_doors {n a p r : ℕ} (enough : 7 ≤ n)
    (ha : 1 ≤ a) (ha' : a ≤ 3) :
    1 ≤ p+n-1 ∧ 1 ≤ r+hits a (p+n-1)-1 := by
  have sent : 2 ≤ hits a (p+n-1) := (at_least a (p+n-1) 1 ha ha').2 (by omega)
  omega

/-- A paid issue followed by exhaustion leaves one resident. The measured
    incoming and outgoing totals then determine the unknown initial holding. -/
theorem infer_holding {initial received issued : ℕ} (paid : 0 < issued)
    (cleared : issued = initial+received-1) :
    initial = issued+1-received := by omega

/-- At six inputs the most delayed upstream door and an empty resident at each
    counter give only one onward payment. No downstream door is exposed. -/
theorem six_hides_door : hits 3 (6-1) = 1 ∧ hits 3 (6-1)-1 = 0 := by decide

end OPH.ThresholdMultiplicity
