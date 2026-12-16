import Mathlib.NumberTheory.Real.Irrational
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Terminal displacement obstruction and an alternative algebra of turned
screens. Common calibration, actual endpoint availability and the meaning
of the area readings are independent physical premises. -/

namespace ReciprocalSeam.PortTurns

noncomputable section

private theorem irrationalFactor {d t : ℚ}
    (h : Real.sqrt 3 * (d : ℝ) = (t : ℝ)) : (t : ℝ) = 0 := by
  by_cases hd : (d : ℝ) = 0
  · simpa [hd] using h.symm
  have hi : Irrational (Real.sqrt 3) := by simpa using Nat.prime_three.irrational_sqrt
  exfalso
  apply hi.ne_rat (t/d)
  rw [Rat.cast_div]
  exact (eq_div_iff hd).mpr h

/-- Equal perpendicular legs in the terminal plane must have zero length.
In the cyclic projection (Y,Z±X) the Y and Z unit legs would still be
equal and perpendicular after a common similarity. Translation cancels
when taking displacements. -/
theorem noSquare (a b c d : ℚ) (x u : ℝ)
    (hx : x = Real.sqrt 3 * a) (hu : u = Real.sqrt 3 * c)
    (orth : x*u + (b : ℝ)*d = 0)
    (same : x^2 + (b : ℝ)^2 = u^2 + (d : ℝ)^2) :
    x^2 + (b : ℝ)^2 = 0 := by
  have area : (x*d - (b : ℝ)*u)^2 = (x^2 + (b : ℝ)^2)^2 := by
    calc
      _ = (x^2 + (b : ℝ)^2)*(u^2 + (d : ℝ)^2) - (x*u + (b : ℝ)*d)^2 := by ring
      _ = _ := by rw [← same, orth]; ring
  have det : x*d - (b : ℝ)*u = Real.sqrt 3 * ((↑(a*d-b*c : ℚ)) : ℝ) := by
    rw [hx, hu]
    push_cast
    ring
  have len : x^2 + (b : ℝ)^2 = (↑(3*a^2+b^2 : ℚ) : ℝ) := by
    rw [hx, mul_pow, Real.sq_sqrt (by norm_num : (0 : ℝ) ≤ 3)]
    push_cast
    rfl
  rw [det, len] at area
  rw [len]
  rcases sq_eq_sq_iff_eq_or_eq_neg.mp area with h | h
  · exact irrationalFactor h
  · rw [← Rat.cast_neg] at h
    simpa only [Rat.cast_neg, neg_eq_zero] using irrationalFactor h

/-- Squared oriented areas for the planes (X,Y+Z) and (X,Y-Z). -/
def pair (y z : ℝ) := (z-y)^2 + (z+y)^2

theorem unturned (y z : ℝ) : pair y z = 2*(y^2+z^2) := by
  unfold pair
  ring

/-- Turn the first axis towards ±Y or ±Z. The transverse coordinates
of the same bivector then have the opposite sign on the sine term. -/
def xy (x y z : ℝ) :=
  pair ((y - Real.sqrt 3*x)/2) z + pair ((y + Real.sqrt 3*x)/2) z

def xz (x y z : ℝ) :=
  pair y ((z - Real.sqrt 3*x)/2) + pair y ((z + Real.sqrt 3*x)/2)

theorem xy_sum (x y z : ℝ) : xy x y z = 3*x^2 + y^2 + 4*z^2 := by
  unfold xy pair
  linarith only [congrArg (fun t : ℝ => t*x^2) (Real.sq_sqrt (by norm_num : (0 : ℝ) ≤ 3))]

theorem xz_sum (x y z : ℝ) : xz x y z = 3*x^2 + 4*y^2 + z^2 := by
  unfold xz pair
  linarith only [congrArg (fun t : ℝ => t*x^2) (Real.sq_sqrt (by norm_num : (0 : ℝ) ≤ 3))]

theorem combined (x y z : ℝ) :
    pair y z / 2 + xy x y z + xz x y z = 6*(x^2+y^2+z^2) := by
  rw [unturned, xy_sum, xz_sum]
  ring

assert_no_sorry noSquare
assert_no_sorry unturned
assert_no_sorry xy_sum
assert_no_sorry xz_sum
assert_no_sorry combined

end
end ReciprocalSeam.PortTurns
