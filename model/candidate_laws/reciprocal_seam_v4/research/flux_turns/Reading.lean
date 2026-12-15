import Init

/-!
Parity of the suppressed port on a closed walk of hard-core hops.
Group successive visits to a holder in pairs. A bit is true when the
crossing uses the first port. The state p records whether an odd number
of other ports precede this pair.
-/
namespace ReciprocalSeam.FluxTurns

def bit (a : Bool) : Int := if a then 1 else 0

def next (p a b : Bool) : Bool := (p ^^ a) ^^ b

def swaps (p a b : Bool) : Int :=
  bit (p && a) + bit ((p ^^ (!a)) && b)

def crossings (p : Bool) : List (Bool × Bool) → Int
  | [] => 0
  | (a,b) :: rest => swaps p a b + crossings (next p a b) rest

def balance : List (Bool × Bool) → Int
  | [] => 0
  | (a,b) :: rest => bit b - bit a + balance rest

def finalParity (p : Bool) : List (Bool × Bool) → Bool
  | [] => p
  | (a,b) :: rest => finalParity (next p a b) rest

theorem pair (p a b : Bool) :
    (2 * swaps p a b - (bit b - bit a) - bit (next p a b) + bit p) % 4 = 0 := by
  cases p <;> cases a <;> cases b <;> decide

theorem count (p : Bool) (xs : List (Bool × Bool)) :
    (2 * crossings p xs - balance xs - bit (finalParity p xs) + bit p) % 4 = 0 := by
  induction xs generalizing p with
  | nil => simp only [crossings, balance, finalParity]; omega
  | cons x xs ih =>
    obtain ⟨a,b⟩ := x
    have h := pair p a b
    have t := ih (next p a b)
    simp only [crossings, balance, finalParity]
    omega

/-- Equal first-port counts in the two directions suffice by themselves. -/
theorem suppressed (xs : List (Bool × Bool)) (h : balance xs = 0) :
    crossings false xs % 2 = 0 := by
  have t := count false xs
  rw [h] at t
  cases f : finalParity false xs <;> rw [f] at t <;> simp only [bit, Bool.false_eq_true,
    ↓reduceIte] at t <;> omega

open Lean.Grind
variable {F : Type} [CommRing F]

/-- Difference between the squared currents before and after a lower passes. -/
theorem displacement (f : F) : (f+3)^2-f^2 = 6*f+9 := by grind

/-- On integer fields a lower cannot cross at equal electric price. -/
theorem step (f : Int) :
    (f+3)^2 - f^2 ≥ 3 ∨ f^2 - (f+3)^2 ≥ 3 := by
  have h : (f+3)^2 - f^2 = 6*f+9 := by grind
  omega

/-- Local completion of the square at a minimum joined to a higher neighbour.
Multiply by the degree bound to avoid division. The two real axes can be
treated separately. The sign of the edge has been absorbed into y. -/
theorem edge (g d D e x y : F)
    (root : e^2-((D+1)*g+d)*e+g*d = 0) :
    (g-e)*(D*g*(x-y)^2-D*e*x^2+(d-e)*y^2) = D*((g-e)*x-g*y)^2 := by
  calc
    _ = D*((g-e)*x-g*y)^2 + (e^2-((D+1)*g+d)*e+g*d)*y^2 := by grind
    _ = _ := by rw [root]; grind

end ReciprocalSeam.FluxTurns
