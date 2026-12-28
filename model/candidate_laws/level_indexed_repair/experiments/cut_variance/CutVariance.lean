import Mathlib.Tactic

namespace RecordedCut

open scoped BigOperators

/-- Sum the native balance on a region that returns to its opening stock.
Interior transfers cancel exactly. Boundary loss is represented by a payee outside. -/
theorem outward_of_clearance {Home Ticket : Type*} [DecidableEq Home]
    (region : Finset Home) (tickets : Finset Ticket) (payer payee : Ticket → Home)
    (grants : Home → ℤ)
    (balance : ∀ h ∈ region, grants h = ∑ t ∈ tickets,
      ((if h = payer t then (1:ℤ) else 0) - (if h = payee t then 1 else 0))) :
    ∑ h ∈ region, grants h = ∑ t ∈ tickets,
      ((if payer t ∈ region then (1:ℤ) else 0) -
       (if payee t ∈ region then 1 else 0)) := by
  classical
  calc
    _ = ∑ h ∈ region, ∑ t ∈ tickets,
        ((if h = payer t then (1:ℤ) else 0) - (if h = payee t then 1 else 0)) :=
      Finset.sum_congr rfl balance
    _ = _ := by
      rw [Finset.sum_comm]
      apply Finset.sum_congr rfl
      intro t _
      simp [Finset.sum_sub_distrib]

/-- Equal weights on all settings of independent switches with specified increments. -/
def fair (bs : List ℚ) (f : ℚ → ℚ) (x : ℚ) : ℚ :=
  match bs with
  | [] => f x
  | b :: rest => (fair rest f x + fair rest f (x + b)) / 2

theorem mean (bs : List ℚ) (x : ℚ) :
    fair bs id x = x + bs.sum / 2 := by
  induction bs generalizing x with
  | nil => simp [fair]
  | cons b bs ih => simp only [fair, ih, List.sum_cons]; ring

theorem secondMoment (bs : List ℚ) (x : ℚ) :
    fair bs (fun z => z^2) x =
      (x + bs.sum / 2)^2 + (bs.map (fun b => b^2)).sum / 4 := by
  induction bs generalizing x with
  | nil => simp [fair]
  | cons b bs ih => simp only [fair, ih, List.sum_cons, List.map_cons]; ring

theorem variance (bs : List ℚ) (x : ℚ) :
    fair bs (fun z => z^2) x - (fair bs id x)^2 =
      (bs.map (fun b => b^2)).sum / 4 := by
  rw [secondMoment, mean]
  ring

end RecordedCut
