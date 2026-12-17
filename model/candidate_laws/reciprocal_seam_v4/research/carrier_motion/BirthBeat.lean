import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Discrete comparisons on a five-holder release. Two integers encode
real and imaginary numerators at a common denominator. The bounds on
operator evolution and the optical limit are analytic steps in the paper. -/
namespace ReciprocalSeamV4.BirthBeat

abbrev Word := Nat × Nat

def move (k i : Nat) : Nat :=
  if i = k then k+1 else if i = k+1 then k else i

/-- Sum over the unobserved alternatives at each contact at zero price.
The denominator doubles per contact. If the colours agree both branches
end at the same word and their sum is the identity. -/
def amp (out : Word) : List Nat → Word → ℤ × ℤ
  | [], w => if w = out then (1,0) else (0,0)
  | k :: ks, w =>
    let a := amp out ks w
    let b := amp out ks (move k w.1, move k w.2)
    (a.1+a.2+b.1-b.2, a.2-a.1+b.1+b.2)

def cycle : List Nat := [1,0,2,3]

theorem transitions :
    amp (2,0) cycle (2,1) = (4,-4) ∧
    amp (1,0) cycle (2,0) = (8,0) ∧
    amp (4,1) (cycle ++ cycle) (1,0) = (80,128) := by
  decide +kernel

def chargeSum (i j k : Nat) : ℤ :=
  (k : ℤ) - (if i < k then 1 else 0) - (if j < k then 4 else 0)

def price (i j : Nat) : ℤ :=
  (chargeSum i j 1)^2+(chargeSum i j 2)^2+(chargeSum i j 3)^2+(chargeSum i j 4)^2

theorem priceBounds : ∀ i j : Fin 5, i ≠ j →
    6 ≤ price i.val j.val ∧ price i.val j.val ≤ 23 := by
  decide +kernel

/-- Lower bound for the probability of the ordered four-mark path.
The three inputs are the absolute amplitudes after restoring the price. -/
theorem chance (x y z : ℝ)
    (hx : 353/1000 - 17/72 ≤ x) (hy : 1/2 - 17/72 ≤ y)
    (hz : 589/1000 - 17/36 ≤ z) :
    6/1000000 < 1/2 * (x*y*z)^2 := by
  have ha : (353/1000 - 17/72 : ℝ) ≤ x := hx
  have hb : (1/2 - 17/72 : ℝ) ≤ y := hy
  have h : (353/1000-17/72)*(1/2-17/72) ≤ x*y :=
    mul_le_mul ha hb (by norm_num) (by linarith)
  have g : (353/1000-17/72)*(1/2-17/72)*(589/1000-17/36) ≤ x*y*z :=
    mul_le_mul h hz (by norm_num) (by linarith)
  have p : (35/10000:ℝ) ≤ x*y*z := by linarith
  have := mul_le_mul p p (by norm_num) (by linarith)
  nlinarith only [this]

def det (a b c d e f g h i : ℝ) : ℝ :=
  a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g)

/-- The successive displacements BC → AC → AB → BE.
u and v are the excess half-lengths of AC and BE above 1/2. -/
theorem volume (a b u v : ℝ) (ha : 0 < a) (hb : 0 < b)
    (hu : 0 < u) (hv : 0 < v) :
    0 < det (-a/2) (-b/2) u (a/2) (-b/2) (-u) ((a+b)/2) (3*b/2) v := by
  have h : 0 < b * (u*(a+b) + a*v) :=
    mul_pos hb (add_pos (mul_pos hu (add_pos ha hb)) (mul_pos ha hv))
  unfold det
  linarith only [h]

/-- The two phase quadratures isolate a product of return amplitudes. -/
theorem scan (x y a b : ℝ) :
    let r := fun u v => (x+u)^2 + (y+v)^2
    (r a b - r (-a) (-b))/4 = x*a+y*b ∧
    (r b (-a) - r (-b) a)/4 = x*b-y*a := by
  dsimp
  constructor <;> ring

/-- The relative momentum after the two time shifts, with the
positive factor E+q left on both sides. -/
theorem shell (x y p t E q h : ℝ)
    (sum : p^2+t^2=E^2-q^2) (diff : x^2+y^2=q^2+h^2)
    (mixed : x*p+y*t=E*h) :
    ((E+q)*x-h*p)^2+((E+q)*y-h*t)^2=((E+q)*q)^2 := by
  linear_combination h^2 * sum + (E+q)^2 * diff - 2*(E+q)*h * mixed

theorem aperture (x y a b : ℝ) :
    (x*a+y*b)^2+(x*b-y*a)^2=(x^2+y^2)*(a^2+b^2) := by ring

/-- Unit gain at a quarter period and half that depth fixes the two
possible phase signs. The second equation has the denominator cleared. -/
theorem signs (u v : ℝ) (h : u^2+v^2=1) (k : (1+u)^2+v^2=2) :
    u=0 ∧ (v=1 ∨ v= -1) := by
  have hu : u=0 := by linarith
  refine ⟨hu, ?_⟩
  have hz : (v-1)*(v+1)=0 := by nlinarith
  rcases mul_eq_zero.mp hz with g | g
  · exact Or.inl (by linarith)
  · exact Or.inr (by linarith)

/-- The last optical lag spans two elementary steps. On a bounded
interval its ratio to the first lag is strictly below the half-line value. -/
theorem bounded (r u v : ℝ) (hu : 0 < u) (hv : 0 < v)
    (hur : u < r) (hvu : v < u) :
    r*u*(1+v) < r^2*(1+r) := by
  have hr := lt_trans hu hur
  have h := mul_lt_mul_of_pos_left hur hr
  have k := mul_lt_mul_of_pos_right h (show 0 < 1+v by linarith)
  have j := mul_lt_mul_of_pos_left (show 1+v < 1+r by linarith) (mul_pos hr hr)
  linarith only [k,j]

theorem halfLine (r : ℝ) : r^2 + r^3 = r^2*(1+r) := by ring

assert_no_sorry bounded
assert_no_sorry halfLine
assert_no_sorry transitions
assert_no_sorry priceBounds
assert_no_sorry chance
assert_no_sorry volume
assert_no_sorry scan
assert_no_sorry shell
assert_no_sorry aperture
assert_no_sorry signs

end ReciprocalSeamV4.BirthBeat
