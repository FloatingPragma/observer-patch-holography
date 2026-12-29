import Mathlib.Data.Nat.Basic

/-! One component of a carried clock. A receipt takes the maximum of the two
local readings. An issuer's own date can also be written on either arm. -/
namespace OPH.CarriedDates

abbrev Clocks (ι : Type*) := ι → Nat

def AgreeAbove {ι : Type*} (cut : Nat) (a b : Clocks ι) : Prop :=
  ∀ i, max cut (a i) = max cut (b i)

inductive Step (ι : Type*) where
  | receipt (payer payee : ι)
  | issuer (site : ι) (date : Nat)

def step {ι : Type*} [DecidableEq ι] (a : Clocks ι) : Step ι → Clocks ι
  | .receipt u v => fun i => if i = v then max (a u) (a v) else a i
  | .issuer u t => fun i => if i = u then t else a i

private theorem cap_merge (c x y : Nat) :
    max c (max x y) = max (max c x) (max c y) := by omega

theorem step_agrees {ι : Type*} [DecidableEq ι] {c} {a b : Clocks ι}
    (h : AgreeAbove c a b) (s : Step ι) : AgreeAbove c (step a s) (step b s) := by
  intro i
  cases s with
  | receipt u v =>
    by_cases hi : i = v
    · simp only [step, if_pos hi]
      rw [cap_merge c (a u) (a v), cap_merge c (b u) (b v), h u, h v]
    · simpa [step,hi] using h i
  | issuer u t =>
    by_cases hi : i = u
    · simp [step,hi]
    · simpa [step,hi] using h i

theorem all_steps {ι : Type*} [DecidableEq ι] {c} {a b : Clocks ι}
    (h : AgreeAbove c a b) (steps : List (Step ι)) :
    AgreeAbove c (steps.foldl step a) (steps.foldl step b) := by
  induction steps generalizing a b with
  | nil => exact h
  | cons s rest ih => exact ih (step_agrees h s)

theorem read_saturated {ι : Type*} {c} {a b : Clocks ι} (h : AgreeAbove c a b)
    (i : ι) (ha : c ≤ a i) (hb : c ≤ b i) : a i = b i := by
  simpa only [max_eq_right ha, max_eq_right hb] using h i

end OPH.CarriedDates
