import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Two observers append opposite ends of one segment. Each quantity is a difference
between two optical dates of receptions on copies at the same sender. -/
namespace ReciprocalSeamV5.EchoLoop

/-- The two optical span ratios multiply to one. Each observer has a separate
detour and scale. Each terminal has its own positive gain. -/
theorem closure {a b c d x y u v : ℝ}
    (ha : a = u*x) (hb : b = v*x) (hc : c = v*y) (hd : d = u*y) :
    b*d = a*c := by
  rw [ha, hb, hc, hd]
  ring

/-- Sufficiency for the four positive spans with unknown scales. -/
theorem realize {a b c d : ℝ} (ha : 0 < a) (hb : 0 < b) (hd : 0 < d)
    (eq : b*d = a*c) :
    ∃ x y u v : ℝ, 0 < x ∧ 0 < y ∧ 0 < u ∧ 0 < v ∧
      a = u*x ∧ b = v*x ∧ c = v*y ∧ d = u*y := by
  refine ⟨a, d, 1, b/a, ha, hd, one_pos, div_pos hb ha, ?_⟩
  have h : b/a*d = c := by
    rw [div_mul_eq_mul_div, div_eq_iff ha.ne', eq, mul_comm a c]
  simp [h, ha.ne']

/-- One strict decrease and no increase on the other clock falsify closure. -/
theorem noDrop {a b c d : ℝ} (hb : 0 < b) (hc : 0 < c)
    (drop : b < a) (hold : d ≤ c) (eq : b*d = a*c) : False := by
  exact (ne_of_lt (lt_of_le_of_lt (mul_le_mul_of_nonneg_left hold hb.le)
    (mul_lt_mul_of_pos_right drop hc))) eq

/-- In the exponential family q and r multiply the two optical spans when
their endpoints shift by one proper period at the respective senders. -/
theorem rates {a b c d q r : ℝ} (ha : 0 < a) (hc : 0 < c)
    (h₁ : b = q*a) (h₂ : d = r*c) (eq : b*d = a*c) : q*r = 1 := by
  apply mul_right_cancel₀ (mul_pos ha hc).ne'
  rw [h₁,h₂] at eq
  rw [one_mul]
  linarith only [eq]

/-- Common station offsets disappear in the four comparisons. -/
theorem detour {f g h i p q r s t : ℝ}
    (hp : f = r + t*p) (hq : g = r + t*q)
    (hs : h = s + t*p) (ht : i = s + t*q) : g-f = i-h := by
  linarith

/-- Static direct propagation with nonnegative delays. A two-edge return
and the reverse observed extension bound each sender's optical unit. -/
theorem additive {x y a b c d : ℝ}
    (ha : 0 ≤ a) (hb : 0 ≤ b) (hc : 0 ≤ c) (hd : 0 ≤ d)
    (left : 2*x ≤ x - a + y - b) (right : 2*y ≤ y - c + x - d) :
    x = y ∧ a = 0 ∧ b = 0 ∧ c = 0 ∧ d = 0 := by
  repeat' first | constructor | linarith

/-- A finite current interval increases the extended-to-base span ratio
relative to the expanding half-line. Both endpoints have moved forward. -/
theorem tilt {a b u v c : ℝ}
    (ha : u < a) (hb : v < b) (hu : 0 < u) (hv : 0 < v) (hc : 0 < c) :
    (1 + c*u)*(1 + c*v) < (1 + c*a)*(1 + c*b) := by
  have h₁ : 0 < 1+c*u := by linarith [mul_pos hc hu]
  have h₂ : 0 < 1+c*b := by linarith [mul_pos hc (lt_trans hv hb)]
  calc
    _ < (1 + c*u)*(1+c*b) := mul_lt_mul_of_pos_left (by linarith [mul_lt_mul_of_pos_left hb hc]) h₁
    _ < _ := mul_lt_mul_of_pos_right (by linarith [mul_lt_mul_of_pos_left ha hc]) h₂

/-- Equality of the product with its minimal possible value forces both ratios. -/
theorem equality {x y r s : ℝ}
    (hx : 0 < x) (hy : 0 < y) (hr : x ≤ r) (hs : y ≤ s)
    (h : r*s=x*y) : x = r ∧ y = s := by
  constructor
  · by_contra! hne
    exact noDrop hx (lt_of_lt_of_le hy hs) (lt_of_le_of_ne hr hne) hs h.symm
  · by_contra! hne
    exact noDrop hy (lt_of_lt_of_le hx hr) (lt_of_le_of_ne hs hne) hr
      (by rw [mul_comm s, mul_comm y, h])

assert_no_sorry tilt
assert_no_sorry equality
assert_no_sorry closure
assert_no_sorry realize
assert_no_sorry noDrop
assert_no_sorry rates
assert_no_sorry detour
assert_no_sorry additive
end ReciprocalSeamV5.EchoLoop
