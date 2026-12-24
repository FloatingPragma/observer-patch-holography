import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Optical bounds from inclusions and absences. All times are scalar
optical coordinates of named events, with one cutoff per receiving event.
The experiment supplies the incidences under the two stated order rules. -/
namespace Loom.Cutoff

theorem split {e a b xa xb d : ℝ} (hit : e + xa ≤ a)
    (miss : b < e + xb) (route : xb ≤ xa + d) : b - a < d := by
  linarith

/-- The three signed routing discrepancies need not vanish separately. -/
theorem elapsed {x y p s l k b f a m n q t xa xb yb ya pa pq aq ab ba : ℝ}
    (x₁ : x+xa ≤ a) (x₂ : b < x+xb) (y₁ : y+yb ≤ b) (y₂ : m < y+ya)
    (p₁ : p+pa ≤ m) (p₂ : q < p+pq) (a₁ : l+aq ≤ q)
    (a₂ : k+ab ≤ n) (b₁ : n+ba ≤ f) (start : a ≤ s) (late : f ≤ t) :
    l-s < t-k + ((xb-xa-ab)+(ya-yb-ba)+(pq-pa-aq)) := by
  linarith

theorem horizon {s l k t z rho : ℝ} (later : l ≤ k) (finish : t < z)
    (bound : l-s < t-k+rho*(z-s)) :
    (1-rho)*(z-s) < 2*(z-l) := by
  linarith

/-- Upper bound by repeated imports on an even number of alternating legs. -/
theorem six {a b c d e f g r : ℝ} (h₁ : a+r ≤ b) (h₂ : b+r ≤ c)
    (h₃ : c+r ≤ d) (h₄ : d+r ≤ e) (h₅ : e+r ≤ f) (h₆ : f+r ≤ g) :
    6*r ≤ g-a := by linarith

/-- The norm of the difference of two opposite-site vectors is at most
the sum of the lengths of the corresponding two short edges. -/
theorem edge {d e a b u v x y t : ℝ}
    (h₁ : 12*d ≤ a+b) (h₂ : 12*e ≤ u+v)
    (h₃ : a < 2*x) (h₄ : u < 2*x) (h₅ : b < 2*y) (h₆ : v < 2*y)
    (ht : t ≤ d+e) : 3*t < x+y := by linarith

theorem unit_chord {a b r c : ℝ} (ha : 0 < a) (hb : 0 < b)
    (hr : 0 ≤ r) (close : 3*r < a+b)
    (norm : r^2 = (a-b)^2+a*b*c^2) : c^2 < 4/9 := by
  have bound : (3*r)^2 < (a+b)^2 := by nlinarith
  by_contra! h
  have step := mul_le_mul_of_nonneg_left h (mul_pos ha hb).le
  nlinarith [sq_nonneg (a-b)]

theorem labels {a b : ℝ} (ha : 0 ≤ a) (hb : 0 ≤ b)
    (x : 1 ≤ 2*a^2) (y : 1 ≤ 2*b^2) : 4/3 < a+b := by
  have : 2/3 < a := by nlinarith
  have : 2/3 < b := by nlinarith
  linarith

/-- With labels in cyclic order 0,1,2,3, the parity of traversing
3--0 on an edge and its opposite equals a change of half. -/
def bridge (i j : Fin 4) : Bool := (i == 3 && j == 0) || (i == 0 && j == 3)

theorem parity : ∀ i j : Fin 4, i+2 ≠ j →
    xor (bridge i j) (bridge (i+2) (j+2)) =
      xor (decide (i<2)) (decide (j<2)) := by decide

theorem triangle : ∀ i j k : Fin 4, i+2 ≠ j → j+2 ≠ k → k+2 ≠ i →
    xor (bridge i j) (xor (bridge j k) (bridge k i)) = false := by decide

theorem cross {d x y s u a b c e w v : ℝ}
    (h₁ : s+d ≤ a) (h₂ : a+d ≤ b) (h₃ : b+d ≤ v)
    (k₁ : u+d ≤ c) (k₂ : c+d ≤ e) (k₃ : e+d ≤ w)
    (h : w-s < 2*x) (k : v-u < 2*y) : 3*d < x+y := by
  linarith

theorem quadrangle {V : Type*} [NormedAddCommGroup V] [InnerProductSpace ℝ V]
    (a b c d : V) : ‖a-b‖^2 + ‖c-d‖^2 ≤
      ‖a-c‖^2 + ‖a-d‖^2 + ‖b-c‖^2 + ‖b-d‖^2 := by
  have h := sq_nonneg ‖(a-c)-(d-b)‖
  simp only [norm_sub_sq_real, inner_sub_left, inner_sub_right] at h ⊢
  rw [real_inner_comm b d, real_inner_comm b c] at h
  linarith

theorem short {d x y : ℝ} (hd : 0 ≤ d) (h : 3*d < x+y) :
    4*d^2 < x^2+y^2 := by
  have : (3*d)^2 < (x+y)^2 := by nlinarith
  nlinarith [sq_nonneg (x-y), sq_nonneg d]

-- A packet from j hits i and misses the opposite of j. A packet
-- from the opposite of i then hits that same receiver and misses i.
theorem two {a b c e f d g r s : ℝ}
    (h : e+d ≤ a) (m : b < e+s) (k : f+g ≤ b) (n : c < f+r) :
    c-a < r+s-d-g := by linarith

theorem turn {a b c u v w d g r s : ℝ}
    (lo : a+d ≤ b) (hi : b+d ≤ c) (lo' : u+g ≤ v) (hi' : v+g ≤ w)
    (l : c-a < r+s-d-g) (m : w-u < r+s-d-g) :
    2*(d+g) < r+s := by linarith

theorem angle {a b r c : ℝ} (ha : 0 < a) (hb : 0 < b)
    (hr : 0 ≤ r) (close : 2*r < a+b)
    (norm : r^2 = (a-b)^2+a*b*c^2) : c^2 < 1 := by
  have bound : (2*r)^2 < (a+b)^2 := by nlinarith
  by_contra! h
  have step := mul_le_mul_of_nonneg_left h (mul_pos ha hb).le
  nlinarith [sq_nonneg (a-b)]

theorem angular_cycle {w : ℤ} (small : |w| < 1) : w = 0 := by
  rw [abs_lt] at small
  omega

theorem odd_turn (k : ℤ) : 2*k+1 ≠ 0 := by omega

theorem chain_limit {s l k t z n : ℝ} (hn : 0 < n) (later : l ≤ k)
    (finish : t < z) (bound : l-s < n*(t-k)) : z-s < (1+n)*(z-l) := by
  nlinarith [mul_lt_mul_of_pos_left (show t-k < z-l by linarith) hn]

-- An oblique boost of speed 3/5 along (1,2,2)/3. All four
-- displayed components are multiplied by 36.
theorem tilted (t x y z : ℝ) :
    (45*t-9*(x+2*y+2*z))^2 -
    ((36*x+(x+2*y+2*z)-9*t)^2 +
     (36*y+2*(x+2*y+2*z)-18*t)^2 +
     (36*z+2*(x+2*y+2*z)-18*t)^2) =
    36^2*(t^2-(x^2+y^2+z^2)) := by ring

assert_no_sorry two
assert_no_sorry turn
assert_no_sorry angle
assert_no_sorry angular_cycle
assert_no_sorry odd_turn
assert_no_sorry chain_limit
assert_no_sorry tilted
assert_no_sorry split
assert_no_sorry elapsed
assert_no_sorry horizon
assert_no_sorry six
assert_no_sorry edge
assert_no_sorry unit_chord
assert_no_sorry labels
assert_no_sorry parity
assert_no_sorry triangle
assert_no_sorry cross
assert_no_sorry quadrangle
assert_no_sorry short
end Loom.Cutoff
