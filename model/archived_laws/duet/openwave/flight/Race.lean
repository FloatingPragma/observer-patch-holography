import Mathlib.Analysis.SpecificLimits.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

set_option autoImplicit false

/-!
# Two competing face payments under feedback

X may encode the entire record before a question. The hazards a and b
are the unconditional probabilities of the two payments on that question.
K carries the continuation value on nonpayment branches, weighted by
their probabilities. Its hypotheses follow from a positive linear
expectation of total mass 1-a-b. The continuation may change all later
rates. The hypotheses must hold on every reachable transient record.
-/

namespace OPH.Duet.Race

structure Kernel (X : Type*) where
  a : X → ℝ
  b : X → ℝ
  δ : ℝ
  pos : 0 < δ
  probs : ∀ x, 0 ≤ a x ∧ 0 ≤ b x ∧ a x + b x ≤ 1
  absorb : ∀ x, δ ≤ a x + b x
  K : (X → ℝ) → X → ℝ
  mono : Monotone K
  zero : ∀ x, K (fun _ => 0) x = 0
  shift : ∀ (f : X → ℝ) (c : ℝ) (x : X),
    K (fun y => f y + c) x = K f x + c * (1 - (a x + b x))

variable {X : Type*} (R : Kernel X)

theorem constant (c : ℝ) (x : X) :
    R.K (fun _ => c) x = c * (1 - (R.a x + R.b x)) := by
  simpa [R.zero] using R.shift (fun _ => 0) c x

/-- Probability of no payment through n questions. -/
theorem survival (n : ℕ) (x : X) :
    0 ≤ R.K^[n] (fun _ => 1) x ∧ R.K^[n] (fun _ => 1) x ≤ (1 - R.δ)^n := by
  induction n generalizing x with
  | zero => simp
  | succ n ih =>
    rw [Function.iterate_succ_apply', pow_succ]
    have lo := R.mono (show (fun _ => (0 : ℝ)) ≤ R.K^[n] (fun _ => 1)
      from fun y => (ih y).1) x
    have hi := R.mono (show R.K^[n] (fun _ => 1) ≤ (fun _ => (1 - R.δ)^n)
      from fun y => (ih y).2) x
    rw [R.zero] at lo
    rw [constant] at hi
    exact ⟨lo, hi.trans (mul_le_mul_of_nonneg_left
      (sub_le_sub_left (R.absorb x) 1) ((ih x).1.trans (ih x).2))⟩

open Filter Topology in
theorem absorption (x : X) :
    Tendsto (fun n : ℕ => R.K^[n] (fun _ => 1) x) atTop (𝓝 0) := by
  have h : 0 ≤ 1 - R.δ := sub_nonneg.mpr ((R.absorb x).trans (R.probs x).2.2)
  exact tendsto_of_tendsto_of_tendsto_of_le_of_le tendsto_const_nhds
    (tendsto_pow_atTop_nhds_zero_of_lt_one h (by linarith [R.pos]))
    (fun n => (survival R n x).1) (fun n => (survival R n x).2)

/-- Maximum principle with a uniform additive error. No maximizing
record need exist, even for a continuum of conditional preparations. -/
theorem comparison {u v : X → ℝ} {ε : ℝ} (he : 0 ≤ ε)
    (bounded : ∃ B, ∀ y, u y - v y ≤ B)
    (step : ∀ y, u y - v y ≤ R.K u y - R.K v y + ε) (x : X) :
    u x - v x ≤ ε / R.δ := by
  let S := Set.range (fun y => u y - v y)
  let d := sSup S
  obtain ⟨B, hb⟩ := bounded
  have hbdd : BddAbove S := ⟨B, by rintro _ ⟨y, rfl⟩; exact hb y⟩
  have hd (y : X) : u y - v y ≤ d := le_csSup hbdd ⟨y, rfl⟩
  rcases le_total d 0 with hn | hp
  · exact (hd x).trans (hn.trans (div_nonneg he R.pos.le))
  have h : d ≤ d * (1 - R.δ) + ε := by
    apply csSup_le (show S.Nonempty from ⟨_, x, rfl⟩)
    rintro _ ⟨y, rfl⟩
    have hK := R.mono (show u ≤ (fun z => v z + d) from
      fun z => by linarith [hd z]) y
    rw [R.shift] at hK
    have hu := mul_le_mul_of_nonneg_left (sub_le_sub_left (R.absorb y) 1) hp
    change u y - v y ≤ _
    linarith [step y]
  exact (hd x).trans ((le_div_iff₀ R.pos).mpr (by linarith))

/-- V is the bounded target expectation, r the immediate expected
payoff and P a trial prediction. Only the one-step residual is tested. -/
theorem residual {V P r : X → ℝ} {ε : ℝ} (he : 0 ≤ ε)
    (bounded : ∃ B, ∀ y, |V y - P y| ≤ B)
    (exactValue : ∀ y, V y = r y + R.K V y)
    (test : ∀ y, |r y + R.K P y - P y| ≤ ε) (x : X) :
    |V x - P x| ≤ ε / R.δ := by
  obtain ⟨B, hb⟩ := bounded
  apply abs_sub_le_iff.mpr
  constructor
  · apply comparison R he ⟨B, fun y => (abs_le.mp (hb y)).2⟩
    intro y
    linarith [exactValue y, (abs_le.mp (test y)).2]
  · apply comparison R he ⟨B, fun y => by linarith [(abs_le.mp (hb y)).1]⟩
    intro y
    linarith [exactValue y, (abs_le.mp (test y)).1]

/-- If the first hazard is face 7, any uniform bounds on the
conditional share at one question also hold for its eventual share. -/
theorem shares {V : X → ℝ} {L U : ℝ}
    (prob : ∀ y, 0 ≤ V y ∧ V y ≤ 1)
    (win : ∀ y, V y = R.a y + R.K V y)
    (lo : ∀ y, L * (R.a y + R.b y) ≤ R.a y)
    (hi : ∀ y, R.a y ≤ U * (R.a y + R.b y)) (x : X) :
    L ≤ V x ∧ V x ≤ U := by
  have lower := comparison R (u := fun _ => L) (v := V) (le_refl 0)
    ⟨L, fun y => sub_le_self _ (prob y).1⟩ (by
      intro y
      rw [constant]
      linarith [lo y, win y]) x
  have upper := comparison R (u := V) (v := fun _ => U) (le_refl 0)
    ⟨1 - U, fun y => sub_le_sub_right (prob y).2 U⟩ (by
      intro y
      rw [constant]
      linarith [hi y, win y]) x
  simp only [zero_div, sub_nonpos] at lower upper
  exact ⟨lower, upper⟩

/-- A common admission factor g cancels separately at each record.
Neither g nor the nonshared factors p and q need be constant. -/
theorem odds {V g p q : X → ℝ} {l h : ℝ} (hl : 0 ≤ l) (hh : 0 ≤ h)
    (prob : ∀ y, 0 ≤ V y ∧ V y ≤ 1)
    (win : ∀ y, V y = R.a y + R.K V y)
    (rates : ∀ y, 0 ≤ g y ∧ R.a y = g y * p y ∧ R.b y = g y * q y)
    (ratio : ∀ y, l * q y ≤ p y ∧ p y ≤ h * q y) (x : X) :
    l / (1+l) ≤ V x ∧ V x ≤ h / (1+h) := by
  apply shares R prob win
  · intro y
    obtain ⟨hg, ha, hb⟩ := rates y
    rw [ha, hb, div_mul_eq_mul_div, div_le_iff₀ (by linarith : 0 < 1+l)]
    linarith [mul_le_mul_of_nonneg_left (ratio y).1 hg]
  · intro y
    obtain ⟨hg, ha, hb⟩ := rates y
    rw [ha, hb, div_mul_eq_mul_div, le_div_iff₀ (by linarith : 0 < 1+h)]
    linarith [mul_le_mul_of_nonneg_left (ratio y).2 hg]

assert_no_sorry constant
assert_no_sorry survival
assert_no_sorry absorption
assert_no_sorry comparison
assert_no_sorry residual
assert_no_sorry shares
assert_no_sorry odds

end OPH.Duet.Race
