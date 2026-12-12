import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-! Finite identities for the four-path receiver. -/
namespace ReciprocalSeam.CatalogueLink.Paths
set_option autoImplicit false

/-- In particular for convolution of truncated histories. Each endpoint
    may have a different filter on each preparation. -/
theorem filters {R : Type} [CommRing R] (x y z w a b p g : R) :
    (a*p*x)*(b*g*w)*(y*z) = (a*g*y)*(b*p*z)*(x*w) := by ring

/-- Coefficient at lag two of the ratio between two histories with
    the same leading two coefficients, after normalization. -/
theorem ratio (u v d : ℝ) :
    (v+d) + u*(-u) + (u*u-v) = d := by ring

/-- First changed coefficient of the normalized scalar cross ratio.
    The return caused by the other launch cancels. -/
theorem aperture (j k : ℝ) :
    ((2/39)*j + (-1/12)*k) - ((-1/12)*k + (-1/9)*j) = (19/117)*j := by ring

theorem cancelled (j k : ℝ) (a b c d : ℝ)
    (ha : a = 2/39*j) (hb : b = -1/12*k)
    (hc : c = -1/9*j) (hd : d = -1/12*k) :
    (a+d)-(b+c) - 19/117*j = 0 := by
  rw [ha,hb,hc,hd,aperture]
  ring

theorem dark (a b : ℝ) (h : 4*a - 3*b = 0) : 3*b = 4*a := by linarith

/-- A signed launch which supplies zero relative phase to the encounter
    leaves the same stock response in the two directions for any phase law. -/
theorem blind (f : ℝ → ℝ) (s a b : ℝ) (h : 4*a - 3*b = 0) :
    f (s+(4*a-3*b)) - f (s-(4*a-3*b)) = 0 := by
  rw [h, add_zero, sub_zero, sub_self]

/-- Superposition and pilot reversal after the final aperture. -/
theorem outer (p x y : ℝ) :
    ((x+p)-(x-p))/2 - ((y+p)-(y-p))/2 = 0 := by ring

assert_no_sorry filters
assert_no_sorry ratio
assert_no_sorry aperture
assert_no_sorry cancelled
assert_no_sorry dark
assert_no_sorry blind
assert_no_sorry outer
end ReciprocalSeam.CatalogueLink.Paths

namespace ReciprocalSeam.CatalogueLink.Paths

/-- Relative electric phases factor through the local projection. -/
theorem relative (E p w : ℝ) :
    ((E+p+w)^2-(E+p)^2) - ((E+w)^2-E^2) = 2*p*w := by ring

/-- A single exit map T U D, with a diagonal path sum D, the free
    advance U and final translation T. W is the incident displacement,
    V is the transported displacement. q permits a scalar exit phase. -/
theorem exitMap {R : Type} [Monoid R] (T U D W V q : R)
    (blindD : D*W=W*D) (propagate : U*W=V*U)
    (shift : T*V=q*V*T) :
    T*U*D*W = q*V*(T*U*D) := by
  rw [mul_assoc (T*U), blindD, ← mul_assoc (T*U),
      mul_assoc T U W, propagate, ← mul_assoc T V U, shift]
  simp only [mul_assoc]

assert_no_sorry relative
assert_no_sorry exitMap
end ReciprocalSeam.CatalogueLink.Paths

namespace ReciprocalSeam.CatalogueLink.Paths

/-- Nonzero-onset histories after normalization are units of the
    truncated history ring. One four-cycle is sufficient and necessary. -/
theorem separable {G : Type} [CommGroup G] (x y z w : G) :
    x*w = y*z ↔ ∃ a b p g : G, x = a*p ∧ y = a*g ∧ z = b*p ∧ w = b*g := by
  constructor
  · intro h
    refine ⟨1, z*x⁻¹, x, y, (one_mul x).symm, (one_mul y).symm, ?_, ?_⟩
    · rw [mul_assoc, inv_mul_cancel, mul_one]
    · calc
        w = x⁻¹ * (x*w) := by rw [← mul_assoc, inv_mul_cancel, one_mul]
        _ = z*x⁻¹*y := by rw [h]; ac_rfl
  · rintro ⟨a,b,p,g,rfl,rfl,rfl,rfl⟩
    ac_rfl

assert_no_sorry separable
end ReciprocalSeam.CatalogueLink.Paths
