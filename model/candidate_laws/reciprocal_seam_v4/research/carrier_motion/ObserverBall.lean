import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Identities for the one-patch filter and the spherical comparison.
The spectral estimates and free-field reconstruction are analytic arguments. -/
namespace ReciprocalSeamV4.ObserverBall

theorem two (x : ℝ) : x^3 + (-x)^3 = 0 := by ring

/-- One edge of energy r occurs at its endpoints with opposite signs. -/
theorem dispersive (a b r : ℝ) :
    (a+r)^3 + (b-r)^3 =
      a^3 + b^3 + 3*(a^2-b^2)*r + 3*(a+b)*r^2 := by ring

/-- The coefficient cannot vanish identically along an edge which has
exactly one endpoint in common with the first edge. -/
theorem neighbour (a b s : ℝ) :
    3*((a+s)+b) - 3*(a+b) = 3*s := by ring

theorem resonance (x y : ℝ) :
    x^3 + (y-x)^3 + (-y)^3 = 3*x*y*(x-y) := by ring

/-- The signed squared interval from an event to the ray at parameter u.
r2 is the squared spatial norm, p the projection on the bearing. -/
theorem cone (T r2 p u : ℝ) :
    (T-u)^2 - (r2-2*u*p+u^2) = T^2-r2-2*u*(T-p) := by ring

theorem reciprocal (T r2 p u : ℝ) (hu : 0<u)
    (hd : r2 < T^2) (hit : T^2-r2 = 2*u*(T-p)) :
    1/u = 2*T/(T^2-r2) - 2*p/(T^2-r2) := by
  have h : 0 < T^2-r2 := by linarith
  field_simp
  linarith

theorem denominator (T r2 : ℝ) (h : r2 < T^2) :
    (2*T/(T^2-r2))^2 - 4*r2/(T^2-r2)^2 = 4/(T^2-r2) := by
  have h' : 0 < T^2-r2 := by linarith
  field_simp
  ring

theorem recover (y d : ℝ) (h : 0 < d) : 2*(2*y/d)/(4/d) = y := by
  field_simp
  ring

theorem nested (a b x y : ℝ) (h : a < b) (hx : y < x) (ha : x+y < a) :
    y < x ∧ x+y < b := ⟨hx, by linarith⟩

theorem midpoint (a x y : ℝ) (hx : y < x) (ha : x+y < 2*a) :
    y < a := by linarith

/-- A fifth bearing can check the prediction independently of a choice
of spatial axes. This algebra uses the rescaled angular projection. -/
theorem affine (c x y s : ℝ) :
    (1-s)*(c-x)+s*(c-y) = c-((1-s)*x+s*y) := by ring

/-- A common rescaling of a monopole and three independent dipoles. -/
theorem minimax (r s t f : ℝ) (hr : 0 < 3*r+s) (hs : 0 < s)
    (lo : r ≤ (1+f)*t) (hi : 3*(1-f)*t ≤ s) (hf : 0 ≤ f) :
    (3*r-s)/(3*r+s) ≤ f := by
  by_cases big : 1 ≤ f
  · rw [div_le_iff₀ hr]
    nlinarith [mul_le_mul_of_nonneg_right big hr.le]
  · rw [div_le_iff₀ hr]
    nlinarith [mul_le_mul_of_nonneg_left lo (show 0 ≤ 1-f by linarith),
      mul_le_mul_of_nonneg_left hi (show 0 ≤ 1+f by linarith)]

theorem reference (g b t t₀ s : ℝ) (hg : 0 < g) (hs : 0 < s) :
    (b+g*t-(b+g*t₀))/(b+g*(t₀+s)-(b+g*t₀)) = (t-t₀)/s := by
  rw [show b+g*(t₀+s)-(b+g*t₀) = g*s by ring]
  field_simp
  ring

theorem antipodal (d e x h : ℝ) (hpair : (d+x)*(e+x) = h*(d+e+2*x)) :
    d*e = (h-x)*(d+e) + (2*h*x-x^2) := by linarith

theorem line (a b r s p q : ℝ) (ha : r = p*a+q) (hb : s = p*b+q)
    (hne : a ≠ b) : (r-s)/(a-b) = p := by
  rw [div_eq_iff (sub_ne_zero.mpr hne), ha, hb]
  ring

theorem root (h x : ℝ) : (h-x)^2 + (2*h*x-x^2) = h^2 := by ring

theorem unique (h k : ℝ) (hh : 0 < h) (hk : 0 < k) (heq : h^2 = k^2) :
    h = k := by nlinarith

/-- A stationary difference of two squared ranges cancels the
unknown squared length of the probe. -/
theorem projection (r s w u : ℝ) (hr : 0 < r) (hs : 0 < s) :
    ((s^2+w+2*s*u)-s^2-(r^2+w-2*r*u)+r^2)/(2*(r+s)) = u := by
  rw [div_eq_iff (by linarith : 2*(r+s) ≠ 0)]
  ring

def form (a b c d e f x y z : ℝ) :=
    a*x^2+b*x*y+c*x*z+d*y^2+e*y*z+f*z^2

theorem six :
    let q := form (-3) 6 (-1) (-3) (-1) 2
    q 1 1 0 = 0 ∧ q 1 0 (-1) = 0 ∧ q 3 2 3 = 0 ∧
    q 0 1 (-1) = 0 ∧ q 2 3 3 = 0 ∧ q 1 1 1 = 0 ∧ q 1 0 0 = -3 := by
  dsimp [form]
  exact ⟨by ring, by ring, by ring, by ring, by ring, by ring, by ring⟩

/-- Five of the six lines plus the first axis determine every coefficient.
The equations use integer representatives before length normalization. -/
theorem seventh (a b c d e f : ℝ)
    (h1 : form a b c d e f 1 1 0 = 0)
    (h2 : form a b c d e f 1 0 (-1) = 0)
    (h3 : form a b c d e f 3 2 3 = 0)
    (h4 : form a b c d e f 0 1 (-1) = 0)
    (h5 : form a b c d e f 2 3 3 = 0)
    (h7 : form a b c d e f 1 0 0 = 0) :
    a = 0 ∧ b = 0 ∧ c = 0 ∧ d = 0 ∧ e = 0 ∧ f = 0 := by
  unfold form at *
  exact ⟨by linarith, by linarith, by linarith, by linarith, by linarith, by linarith⟩

assert_no_sorry projection
assert_no_sorry six
assert_no_sorry seventh
assert_no_sorry minimax
assert_no_sorry reference
assert_no_sorry antipodal
assert_no_sorry line
assert_no_sorry root
assert_no_sorry unique
assert_no_sorry two
assert_no_sorry dispersive
assert_no_sorry neighbour
assert_no_sorry resonance
assert_no_sorry cone
assert_no_sorry reciprocal
assert_no_sorry denominator
assert_no_sorry recover
assert_no_sorry nested
assert_no_sorry midpoint
assert_no_sorry affine
end ReciprocalSeamV4.ObserverBall
