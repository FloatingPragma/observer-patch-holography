import Mathlib.Algebra.Polynomial.Coeff
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Two recorded taps and an independently timed return. -/
namespace ReciprocalSeam.CatalogueLink
open Polynomial
set_option autoImplicit false

/-- Applies also to a finite history ring with delayed terms truncated. -/
theorem shared {A : Type} [CommRing A] (x y f g : A) :
    (f*x)*(g*y) - (f*y)*(g*x) = 0 := by ring

theorem changed {A : Type} [CommRing A] (x y u v a b : A) :
    (x+a*u)*(y+b*v) - (y+a*v)*(x+b*u) = (b-a)*(x*v-y*u) := by ring

/-- x, y are direct pilot taps on slots 4, 2. u, v are the delayed responses
per unit added circulation, in the same order. -/
theorem leading (x y u v : Polynomial ℝ)
    (x0 : x.coeff 0 = 0) (x1 : x.coeff 1 = 1/3)
    (y0 : y.coeff 0 = 0)
    (u0 : ∀ i, i < 15 → u.coeff i = 0)
    (v0 : ∀ i, i < 14 → v.coeff i = 0)
    (v14 : v.coeff 14 = 1/9) :
    (x*v-y*u).coeff 15 = 1/27 := by
  rw [coeff_sub, coeff_mul, coeff_mul]
  have hy : (∑ p ∈ Finset.antidiagonal 15, y.coeff p.1 * u.coeff p.2) = 0 := by
    apply Finset.sum_eq_zero
    rintro ⟨i,j⟩ h
    change y.coeff i * u.coeff j = _
    have h' : i + j = 15 := Finset.mem_antidiagonal.mp h
    by_cases hi : i = 0
    · rw [hi,y0,zero_mul]
    · rw [u0 j (by omega),mul_zero]
  rw [hy,sub_zero,Finset.sum_eq_single (1,14)]
  · change x.coeff 1 * v.coeff 14 = _
    rw [x1,v14]
    ring
  · rintro ⟨i,j⟩ h hne
    change x.coeff i * v.coeff j = _
    have h' : i + j = 15 := Finset.mem_antidiagonal.mp h
    by_cases hi : i = 0
    · rw [hi,x0,zero_mul]
    · have h1 : i ≠ 1 := fun e => hne (Prod.ext e (by change j = 14; omega))
      rw [v0 j (by omega),mul_zero]
  · intro h
    exact (h (Finset.mem_antidiagonal.mpr rfl)).elim

assert_no_sorry shared
assert_no_sorry changed
assert_no_sorry leading
end ReciprocalSeam.CatalogueLink
