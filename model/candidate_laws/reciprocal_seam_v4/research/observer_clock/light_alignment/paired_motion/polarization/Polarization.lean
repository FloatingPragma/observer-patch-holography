import Init

/-!
Scalar calculations for the occupied charge comparison.
The spectral and sampling arguments are in LOOP.md and MOTION.md.
-/
namespace ReciprocalSeam.Polarization
open Lean.Grind

def bill (n : Int) := (n+3)*(n+3) - n*n

def circuit (p : Int) :=
  p*p+(p-3)*(p-3)+(p-1)*(p-1)+(p-2)*(p-2)

theorem wire (u v : Int) :
    bill u + bill (-3-u) + bill (-3-v) + bill v = 0 := by
  unfold bill
  grind

theorem opposite (p : Int) : bill (-p) + bill (p-3) = 0 := by
  unfold bill
  grind

theorem step (p : Int) : circuit (p+1) - circuit p = 8*(p-1) := by
  unfold circuit
  grind

theorem clipHigh (p : Int) (hp : 2 ≤ p) :
    circuit p + 6 < circuit (p+1) := by
  have := step p
  omega

theorem clipLow (p : Int) (hp : p ≤ 0) :
    circuit (p+1) + 6 < circuit p := by
  have := step p
  omega

theorem selected :
    circuit 1 = circuit 2 ∧ bill (-2) = -3 ∧ bill (-1) = 3 := by decide

variable {F : Type} [CommRing F]

theorem uniform (a b u : F) (h : a = b) : u * (a-b) = 0 := by grind

theorem motion (m e x : F) (h : e*e = m*m + x) :
    x - (e-m)*(e-m) = 2*m*(e-m) := by grind

theorem weighted (m a b c d t : F)
    (h : a = 2*m*b) (k : c = 2*m*d) :
    t*a + (1-t)*c = 2*m*(t*b + (1-t)*d) := by grind

theorem offset (a b r : F) : (b+r) - (a+r) = b-a := by grind

theorem displaced (m delta : F) :
    (m+delta) - (-m+delta) = 2*m := by grind

theorem switch (p cost credit : F) :
    p*credit + p*(cost-credit) = p*cost := by grind

end ReciprocalSeam.Polarization
