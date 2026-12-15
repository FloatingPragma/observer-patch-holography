import Init

/-!
The scalar arithmetic of the physical exclusion. The transfer law, singular
value bounds and identification of a continuing record with one Planck
time are hypotheses. The two inequalities express necessary overlap with
the energy window in eV after clearing the SI denominators and squaring.
-/
namespace ReciprocalSeam.PairedEnds

def h : Nat := 662607015 * 10^32
def denom (t : Nat) : Nat := 32 * 1602176634 * t

/-- No positive integer depth can place the smallest positive rest
line between 440 and 760 keV under the stated scale assumptions. -/
theorem excluded (n : Nat)
    (low : 9*h^2 ≤ 4^(n+1)*(denom 540*760000)^2)
    (high : (4^n-1)*(denom 539*440000)^2 ≤ 3*h^2) : False := by
  by_cases hn : n ≤ 72
  · have a : 4^(n+1) ≤ 4^73 := Nat.pow_le_pow_right (by decide) (Nat.succ_le_succ hn)
    have b : 4^73*(denom 540*760000)^2 < 9*h^2 := by decide
    exact (Nat.not_lt_of_ge (Nat.le_trans low (Nat.mul_le_mul_right _ a))) b
  · have a : 4^73 ≤ 4^n := Nat.pow_le_pow_right (by decide) (Nat.lt_of_not_ge hn)
    have b : 3*h^2 < (4^73-1)*(denom 539*440000)^2 := by decide
    exact (Nat.not_lt_of_ge (Nat.le_trans
      (Nat.mul_le_mul_right _ (Nat.sub_le_sub_right a 1)) high)) b

end ReciprocalSeam.PairedEnds
