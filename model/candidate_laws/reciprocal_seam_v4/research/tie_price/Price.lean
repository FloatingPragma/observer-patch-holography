import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NoncommRing
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.NormNum
import Mathlib.Util.AssertNoSorry

/-! Local identities for the tie price and the scalar separation margin.
The hypotheses describe the conditional swaps on an alternating path.
The operator products clear the factors of two in gate conjugation. -/
namespace ReciprocalSeamV4.TiePrice

section Local
variable {R : Type*} [Ring R] (i : R) (ii : i*i = -1) (central : ∀ x, i*x = x*i)
include ii central

private theorem turn (x y : R) :
    (1+i*x)*y*(1-i*x) = y + x*y*x + i*(x*y-y*x) := by
  have sand : i*x*y*(i*x) = -(x*y*x) := by
    rw [← mul_assoc, ← central (i*x*y)]
    simp only [← mul_assoc, ii, neg_mul, one_mul]
  calc
    _ = y - i*x*y*(i*x) + (i*x*y-y*i*x) := by noncomm_ring
    _ = _ := by rw [sand, ← central y]; noncomm_ring

/-- The two sign banks give the positive local density. Here a is the
first bond and b the adjacent one. -/
theorem density (a b : R) (aa : a*a = 1) :
    (1-i*a)*(3-a-2*b)*(1+i*a) =
      2*(3-a-b-a*b*a+i*(a*b-b*a)) := by
  have t := turn (-i) (by simpa using ii) (fun y => by rw [neg_mul, mul_neg, central y])
    a (3-a-2*b)
  rw [neg_mul, ← sub_eq_add_neg, sub_neg_eq_add] at t
  rw [t, show (3 : R) = 1+1+1 by norm_num]
  noncomm_ring [aa]

/-- After removing the first gate from the density, the other gate
also acts on the third site. Its bond c commutes with a and braids with b.
The last term cancels in a periodic sum. -/
theorem stagger (a b c : R) (cc : c*c = 1) (far : c*a = a*c)
    (braid : c*b*c = b*c*b) :
    (1+i*c)*(3-a-2*b)*(1-i*c) =
      2*((3-b-c-b*c*b+i*(b*c-c*b))+(c-a)) := by
  rw [turn i ii central, show (3 : R) = 1+1+1 by norm_num]
  noncomm_ring [far, cc, braid]

end Local

/-- Let y=1−|cos(K/2)| be positive. The two nonnegative radicals r,s
give the lower mode price and a lower bound on every separated channel.
The hypotheses do not require integrality of the tag count n. -/
theorem separation {n c y r s : ℝ} (hn : 2 ≤ n) (hc : 0 ≤ c)
    (hy : 0 < y) (angle : y = 1-c) (hr : 0 ≤ r) (hs : 0 ≤ s)
    (mode : r^2 = n^2 + y*(1+c)) (split : s^2 = n^2 - 2*(n-1)*y) :
    4*y*(1+c)*r/(n*(r+n*c)) < 8*y/(n+s) := by
  have npos : 0 < n := by linarith
  have ypos : 0 < y*(1+c) := by positivity
  have mpos : 0 < 2*(n-1)*y := by
    have : 0 < n-1 := by linarith
    positivity
  have nr : n < r := by nlinarith
  have sn : s < n := by nlinarith
  have rpos : 0 < r := lt_trans npos nr
  have nc : n*c < n := by nlinarith
  have strict : n*c*(n+s) < (n-1)*r*(r+n) := by
    have step : n*c < (n-1)*r := by nlinarith
    exact mul_lt_mul_of_lt_of_le_of_nonneg_of_pos step (by linarith) (by positivity)
      (by nlinarith)
  have diff : (2*n*(r+n*c) - (1+c)*r*(n+s)) * ((n+s)*(r+n)) =
      2*y*(1+c)*((n-1)*r*(r+n)-n*c*(n+s)) := by
    calc
      _ = (1+c)*r*(r+n)*(n^2-s^2) - 2*n*c*(n+s)*(r^2-n^2) := by ring
      _ = _ := by rw [mode, split]; ring
  have pos : 0 < 2*n*(r+n*c) - (1+c)*r*(n+s) := by
    have h := sub_pos.mpr strict
    exact pos_of_mul_pos_left (by rw [diff]; positivity) (by positivity)
  apply (div_lt_div_iff₀ (by positivity : 0 < n*(r+n*c)) (by positivity : 0 < n+s)).mpr
  linarith only [mul_pos hy pos]

assert_no_sorry density
assert_no_sorry stagger
assert_no_sorry separation
end ReciprocalSeamV4.TiePrice
