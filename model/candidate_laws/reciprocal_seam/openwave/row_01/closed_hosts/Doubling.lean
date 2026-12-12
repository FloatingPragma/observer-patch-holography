import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Util.AssertNoSorry

/-! Three absolute balances with the same colour response. Each double
counts once toward each weak response. The third upper count can be a
convex mean. No sign, unit, colour ratio or weak orientation is assumed. -/

namespace ReciprocalSeam.Hosts

/-- Eliminate the unknown colour response. The upper counts in the
two equal-load comparisons lie between zero and the non-colour loads. -/
private theorem integer_window {N p r x z : ℝ} {k : ℤ}
    (hn : 0 < N) (hp : 0 < p) (hr : 2*p ≤ r)
    (hx : 0 ≤ x ∧ x ≤ N-p) (hz : 0 ≤ z ∧ z ≤ N-r)
    (eq : N*(r-p)*(k : ℝ) = p*z-r*x) :
    k = 0 ∨ k = -1 := by
  have rp : 0 < r := by linarith
  have dn : 0 < N*(r-p) := mul_pos hn (by linarith)
  have low : -2 < (k : ℝ) := by
    by_contra! h
    linarith only [eq, mul_le_mul_of_nonneg_left h dn.le,
      mul_nonneg hp.le hz.1, mul_le_mul_of_nonneg_left hx.2 rp.le,
      mul_pos hp rp, mul_le_mul_of_nonneg_left hr hn.le]
  have high : (k : ℝ) < 1 := by
    by_contra! h
    linarith only [eq, mul_le_mul_of_nonneg_left h dn.le,
      mul_nonneg rp.le hx.1, mul_le_mul_of_nonneg_left hz.2 hp.le,
      mul_pos hp rp, mul_le_mul_of_nonneg_left hr hn.le]
  have hl : -2 < k := by exact_mod_cast low
  have hh : k < 1 := by exact_mod_cast high
  omega

/-- Equal totals N, with one auxiliary total N−1. For the upper counts,
only the first difference must be integral. The bound r ≥ 2p applies to
colours across the two N preparations, with p positive. -/
theorem doubling {N p r x y z u v c : ℝ} {k : ℤ}
    (hn : 0 < N) (hp : 0 < p) (hr : 2*p ≤ r)
    (hx : 0 ≤ x ∧ x ≤ N-p) (hz : 0 ≤ z ∧ z ≤ N-r)
    (hk : (k : ℝ) = y-x) (hd : u+v ≠ 0)
    (first : p*c + x*u + (N-p-x)*v = 0)
    (second : p*c + y*u + (N-1-p-y)*v = 0)
    (third : r*c + z*u + (N-r-z)*v = 0) :
    v = 0 ∨ u = 0 := by
  have diff : v - (k : ℝ)*(u-v) = 0 := by
    rw [hk]
    linear_combination first - second
  have gap : u-v ≠ 0 := by
    intro h
    rw [h, mul_zero] at diff
    exact hd (by linarith only [diff, h])
  have cancel : (N*(r-p)*(k : ℝ) - (p*z-r*x))*(u-v) = 0 := by
    linear_combination r*first - p*third - N*(r-p)*diff
  have eq := sub_eq_zero.mp ((mul_eq_zero.mp cancel).resolve_right gap)
  rcases integer_window hn hp hr hx hz eq with h | h
  · rw [h, Int.cast_zero, zero_mul, sub_zero] at diff
    exact Or.inl diff
  · rw [h, Int.cast_neg, Int.cast_one] at diff
    exact Or.inr (by linarith only [diff])

/-- Level 1 with (double,vacancy) counts (1,1), (1,2), (3,3).
Here a,b,h count upper singles only, as in Hosts.lean. -/
theorem doubling_hosts {p r a b : ℤ} {h u v c D : ℝ}
    (hp : 1 ≤ p) (hr : 2*p ≤ r)
    (ha : 0 ≤ a ∧ a ≤ 78-p) (hh : 0 ≤ h ∧ h ≤ 74-r)
    (hd : D ≠ 0) (parent : D = u+v)
    (first : D + p*c + a*u + (78-p-a)*v = 0)
    (second : D + p*c + b*u + (77-p-b)*v = 0)
    (third : 3*D + r*c + h*u + (74-r-h)*v = 0) :
    (v = 0 ∧ u = D) ∨ (u = 0 ∧ v = D) := by
  have pp : (0 : ℝ) < p := by exact_mod_cast (show 0 < p by omega)
  have pr : 2*(p : ℝ) ≤ r := by exact_mod_cast hr
  have pa : 0 ≤ (a : ℝ) ∧ (a : ℝ) ≤ 78-p := by exact_mod_cast ha
  have result := doubling (N := 80) (p := p) (r := r) (k := b-a)
    (x := (a : ℝ)+1) (y := (b : ℝ)+1) (z := h+3) (u := u) (v := v) (c := c)
    (by norm_num) pp pr (by constructor <;> linarith only [pa.1, pa.2])
    (by constructor <;> linarith only [hh.1, hh.2])
    (by rw [Int.cast_sub]; linarith) (parent ▸ hd)
    (by linarith only [first, parent])
    (by linarith only [second, parent])
    (by linarith only [third, parent])
  rcases result with hv | hu
  · exact Or.inl ⟨hv, by linarith only [parent, hv]⟩
  · exact Or.inr ⟨hu, by linarith only [parent, hu]⟩

assert_no_sorry doubling
assert_no_sorry doubling_hosts

end ReciprocalSeam.Hosts
