import Std

/-! Arithmetic of an excursion inserted in a stationary wait. -/
namespace Spindle.Shell

def m : Nat := 1548008755920
def b : Nat := 20*32951280099

/-- An ambiguity in elapsed time of over 42 percent with enough
stationary time left in every leg. -/
theorem room :
    4257*(12*m+1) < 10000*12*b ∧ 10000*12*b < 4258*(12*m+1) ∧
    2*4258 < 9900 ∧ b < m := by decide

/-- Each leg loses an exact integer of low turns even for an
exchange between hands that started this write at different homes. -/
theorem loss (i j : Int) :
    (j-i)*Int.ofNat b = 20*((j-i)*32951280099) := by
  unfold b
  grind

/-- The extra high phase commutes through all appointments.
Summing the low turn losses also drops the appointment indices. -/
theorem telescope (i j k : Int) :
    (j-i)*32951280099 + (k-j)*32951280099 = (k-i)*32951280099 := by
  omega

/-- Even allowing delay, a timely high-branch echo and an
ordinary-branch echo reach different local deadlines. -/
theorem echo : 51 + 900 < 1000 ∧ 4*10003 > 4*10000 := by decide

end Spindle.Shell
