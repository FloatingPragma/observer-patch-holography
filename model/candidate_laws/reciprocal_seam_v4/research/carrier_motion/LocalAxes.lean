import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeamV4.LocalAxes

/-- Arrival multiplies every circular outcome by the same probability.
Unresolved arrivals are retained with zero sign. -/
theorem outcomes (u h : ℝ) :
    let p := h*((1+u)^2/4)
    let m := h*((1-u)^2/4)
    let a := h*((1-u^2)/2)
    p-m=h*u ∧ p+m+a+(1-h)=1 := by
  dsimp
  constructor <;> ring

/-- The leading two by two subpanel distinguishes the six pairings of
three local arms. The third image follows by exclusion. -/
theorem two_by_two (f g : Fin 3 → Fin 3)
    (hf : Function.Injective f) (hg : Function.Injective g)
    (a : f 0 = 0 ↔ g 0 = 0) (b : f 0 = 1 ↔ g 0 = 1)
    (c : f 1 = 0 ↔ g 1 = 0) (d : f 1 = 1 ↔ g 1 = 1) :
    f = g := by
  have e : f 0 ≠ f 1 := fun h => (by decide : (0 : Fin 3) ≠ 1) (hf h)
  have i : f 0 ≠ f 2 := fun h => (by decide : (0 : Fin 3) ≠ 2) (hf h)
  have j : f 1 ≠ f 2 := fun h => (by decide : (1 : Fin 3) ≠ 2) (hf h)
  have k : g 0 ≠ g 2 := fun h => (by decide : (0 : Fin 3) ≠ 2) (hg h)
  have l : g 1 ≠ g 2 := fun h => (by decide : (1 : Fin 3) ≠ 2) (hg h)
  have h0 : f 0 = g 0 := by omega
  have h1 : f 1 = g 1 := by omega
  have h2 : f 2 = g 2 := by omega
  funext x
  have hx : x = 0 ∨ x = 1 ∨ x = 2 := by omega
  rcases hx with rfl|rfl|rfl <;> assumption

/-- When two neighbours give the same three readings, the coefficients
of their difference in a common source triad vanish. The observed
cross table has two -1 diagonal entries, one -d and +d elsewhere. -/
theorem same_readings (d x y z : ℝ) (hd : 0 < d) (hi : 1/3 < d)
    (a : -x+d*y+d*z=0) (b : d*x-y+d*z=0) (c : d*x+d*y-d*z=0) :
    x=0 ∧ y=0 ∧ z=0 := by
  have u : (1+d)*(x-y) = 0 := by linarith
  have v : d*(x+y-z) = 0 := by linarith
  have i := (mul_eq_zero.mp u).resolve_left (by linarith)
  have j := (mul_eq_zero.mp v).resolve_left (by linarith)
  have k : (1-3*d)*x=0 := by
    rw [show y=x by linarith, show z=2*x by linarith] at a
    linarith
  -- The measured d is greater than one third.
  have m := (mul_eq_zero.mp k).resolve_left (by linarith)
  exact ⟨m,by linarith,by linarith⟩

/-- The Gram of the three material arms and the measured cross table
have the same positive determinant even though one raw contrast has
magnitude d instead of one. -/
theorem determinants (d : ℝ) (hd : 5*d^2=1) (hi : d<45/100) :
    1-3*d^2-2*d^3 = -d+2*d^2+3*d^3 ∧
    22/100 < 1-3*d^2-2*d^3 := by
  have h := congrArg (fun q : ℝ => q*d) hd
  dsimp at h
  constructor <;> linarith

/-- A perfect negative reading identifies a local dot product with the
negative of the corresponding remote reading. Two such columns cover
all three unordered pairs in a triad. -/
theorem direct_angle (a b c x y z p q r : ℝ)
    (u : a^2+b^2+c^2=1) (v : x^2+y^2+z^2=1)
    (opposed : a*x+b*y+c*z = -1) :
    a*p+b*q+c*r= -(x*p+y*q+z*r) := by
  have h : (a+x)^2+(b+y)^2+(c+z)^2=0 := by linarith
  have hx : a = -x := by nlinarith [sq_nonneg (a+x),sq_nonneg (b+y),sq_nonneg (c+z)]
  have hy : b = -y := by nlinarith [sq_nonneg (a+x),sq_nonneg (b+y),sq_nonneg (c+z)]
  have hz : c = -z := by nlinarith [sq_nonneg (a+x),sq_nonneg (b+y),sq_nonneg (c+z)]
  rw [hx,hy,hz]
  ring

assert_no_sorry direct_angle
assert_no_sorry outcomes
assert_no_sorry two_by_two
assert_no_sorry same_readings
assert_no_sorry determinants
end ReciprocalSeamV4.LocalAxes
