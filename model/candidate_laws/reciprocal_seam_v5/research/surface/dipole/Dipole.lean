import Init

/-!
Scalar claims for the two port readers, the blank-field correction and
the survival comparison. The graph and statistical arguments are informal.
-/

namespace ReciprocalSeam.Dipole
open Lean.Grind

-- An integer unit of transport cannot be divided among several paths.
theorem edge (x : Int) : x ≤ x*x ∧ -x ≤ x*x := by
  by_cases h : x = 0
  · simp [h]
  rcases Int.lt_or_gt_of_ne h with neg | pos
  · have := Int.mul_nonneg (show 0 ≤ -x by omega) (show 0 ≤ -x-1 by omega)
    grind
  · have := Int.mul_nonneg (show 0 ≤ x by omega) (show 0 ≤ x-1 by omega)
    grind

variable {F : Type} [CommRing F]

-- Polarizing the change in the squared field removes the entire old path.
theorem voltage (f n d : F) :
    ((n+f+d)^2-(n+f)^2) - ((n-f+d)^2-(n-f)^2) = 4*f*d := by grind

-- The two launch distributions each have sum one. A uniform reference
-- subtracts a constant from the coincidence rate.
theorem center (p q u : F) :
    (p-u)*(q-u) = p*q-u*(p+q)+u*u := by grind

-- A geometric series without requiring division.
def times (a : F) : Nat → F
  | 0 => 1
  | n+1 => times a n * a

def sumPowers (a : F) : Nat → F
  | 0 => 0
  | n+1 => sumPowers a n + times a n

theorem cumulative (a : F) (n : Nat) :
    (1-a)*sumPowers a n = 1-times a n := by
  induction n with
  | zero =>
    rw [sumPowers, times]
    grind
  | succ n ih =>
    rw [sumPowers, times]
    grind

-- Subtracting the previous path setting isolates the new port.
theorem previous (a b p q c : F) (h : c*(a-b) = p-q) :
    q+c*(a-b) = p := by grind

-- A fresh gated comparison can either reverse or repeat the transfer.
theorem hazard (a b : F) :
    a*b+(1-a)*(1-b) = 1-a-b+2*a*b := by grind

-- A bridge with entering field f gains three units. Include both prices.
theorem release (f : F) :
    (f+3)^2-f^2 = 6*f+9 := by grind

end ReciprocalSeam.Dipole
