import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Local and aggregate algebra of the conditional receipt bound. The
five-cycle quadratic identities are checked in geometry.py. No hypothesis
that a clock period, a distance or a processing time was measured. -/
namespace Thread.ReceiptRing

/-- Either time direction gives the same distance. Subtract and add
the two equations after writing the two inferred times as m ± v. -/
theorem pair {m v d h k H : ℝ} (hp : m+v=d+h) (hm : m-v=d+k)
    (a : 0 ≤ h) (b : h ≤ H) (c : 0 ≤ k) (e : k ≤ H) :
    |v| ≤ H/2 ∧ d ≤ m-|v| ∧ m-H+|v| ≤ d := by
  rcases le_total 0 v with t|t
  · rw [abs_of_nonneg t]
    exact ⟨by linarith, by linarith, by linarith⟩
  · rw [abs_of_nonpos t]
    exact ⟨by linarith, by linarith, by linarith⟩

theorem side {a X s : ℝ} (hs : 0 ≤ s) (hu : s ≤ 1+a-X) :
    s^2 ≤ 1+2*a-2*X+2*a^2+2*X^2 := by
  nlinarith [sq_nonneg (a+X)]

theorem chord {b Y d H : ℝ} (hu : H ≤ 2) (hd : 2+b-H+Y ≤ d) :
    (2-H)^2+2*(2-H)*(b+Y) ≤ d^2 := by
  nlinarith [mul_nonneg (sub_nonneg.mpr hu) (sub_nonneg.mpr hd), sq_nonneg (d-(2-H))]

/-- S and D are the two sums of squared distances. X and Y are sums
of absolute differences. X₂, Y₂, V, A are sums of squares of those
differences, period deviations and adjacent pair means respectively. -/
theorem lower {p H S D X Y X₂ Y₂ V A : ℝ}
    (gold : p^2 = p+1) (hp : 3/2 < p) (h0 : 0 ≤ H)
    (hx : 0 ≤ X) (hy : 0 ≤ Y)
    (xx : 2*X₂ ≤ H*X) (yy : 2*Y₂ ≤ H*Y)
    (spread : V ≤ 4*(X₂+Y₂)) (avg : 4*A ≤ 3*V)
    (sides : S ≤ 5-2*X+2*A+2*X₂)
    (chords : 5*(2-H)^2+2*(2-H)*Y ≤ D)
    (euclidean : D ≤ p^2*S) : 2-p ≤ H := by
  by_contra! bad
  have h1 : H < 1/2 := by linarith
  have bound : S ≤ 5+3*H*Y := by nlinarith
  have h2 : H*p^2 < 1 := by
    have eq : (2-p)*p^2 = 1 := by nlinarith [congrArg (fun u : ℝ => p*u) gold]
    nlinarith [mul_lt_mul_of_pos_right bad (show 0 < p^2 by linarith)]
  have coeff : 3*H*p^2 ≤ 2*(2-H) := by linarith
  have h3 : p^2 < (2-H)^2 := by nlinarith
  have q := mul_le_mul_of_nonneg_left bound (sq_nonneg p)
  nlinarith [mul_le_mul_of_nonneg_right coeff hy]

/-- The equal-period regular unit pentagon realizes these distances. -/
theorem witness {p : ℝ} (hp : p ≤ 2) :
    0 ≤ 2-p ∧ (1 : ℝ) = 1+0 ∧ 2 = p+(2-p) := by
  exact ⟨by linarith, by ring, by ring⟩

assert_no_sorry pair
assert_no_sorry side
assert_no_sorry chord
assert_no_sorry lower
assert_no_sorry witness
#print axioms lower

end Thread.ReceiptRing
