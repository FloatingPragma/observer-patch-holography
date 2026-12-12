import Mathlib.Tactic.Ring
import Mathlib.Algebra.Module.Basic
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeam.TerminalCorrection
set_option autoImplicit false

variable {R : Type} [Ring R]

/-- A write of minus one accompanies entry into the exchanged order.
    Equivalently, the exchange preserves the corrected reader. -/
theorem correct (e q r x : R)
    (h : e*x-x*e = r*(x*q-q*x)) (hr : r*x=x*r) :
    (e+r*q)*x=x*(e+r*q) := by
  rw [mul_sub, ← mul_assoc r x, hr, mul_assoc x] at h
  rw [add_mul, mul_add, mul_assoc r q]
  have t := sub_eq_sub_iff_add_eq_add.mp h
  exact t.trans (add_comm _ _)

/-- A phase plate diagonal in the order, followed by a partial exchange. -/
theorem gate (e x c s d : R)
    (hx : e*x=x*e) (hc : e*c=c*e) (hs : e*s=s*e) (hd : e*d=d*e) :
    e*((c+s*x)*d)=((c+s*x)*d)*e := by
  rw [← mul_assoc, mul_add, hc, ← mul_assoc e s, hs, mul_assoc s e, hx,
      ← mul_assoc s x, ← add_mul, mul_assoc, hd, ← mul_assoc]

/-- Insert distinct operators in any given order. No pairwise commutation
    of the readers is required. -/
theorem ordered (U V : R) (rows : List (R × R))
    (h : ∀ p ∈ rows, p.1 * U = U * p.2) (undo : V*U=1) :
    V * (rows.map Prod.fst).prod * U = (rows.map Prod.snd).prod := by
  have t : (rows.map Prod.fst).prod * U = U * (rows.map Prod.snd).prod := by
    clear undo
    induction rows with
    | nil => simp
    | cons p ps ih =>
      simp only [List.map_cons, List.prod_cons]
      rw [mul_assoc, ih (fun a ha => h a (List.mem_cons_of_mem p ha)), ← mul_assoc,
          h p (by simp), mul_assoc]
  rw [mul_assoc, t, ← mul_assoc, undo, one_mul]

/-- The uncentered joint harmonic also carries the earlier phase gradient. -/
theorem joint {K : Type} [CommRing K] (l b k a t u : K) :
    k*(l+a*b)-(u+a-t)*(k*b)-k*(l-u*b) = t*(k*b) := by ring

theorem scaled {K : Type} [CommRing K] (x y k : K)
    (h : 2*x=3*y) : 2*(x*k)=3*(y*k) := by
  rw [← mul_assoc, h, mul_assoc]

assert_no_sorry correct
assert_no_sorry gate
assert_no_sorry ordered
assert_no_sorry joint
assert_no_sorry scaled
end ReciprocalSeam.TerminalCorrection

namespace ReciprocalSeam.TerminalCorrection
set_option autoImplicit false

/-- A component orthogonal to the impulse column has no driven part.
    Scalars may be truncated delay polynomials, V operator histories. -/
theorem exterior {R V : Type} [CommRing R] [AddCommGroup V] [Module R V]
    (i j : R) (x y drive : V) :
    j • (x + i • drive) - i • (y + j • drive) = j • x - i • y := by
  rw [smul_add, smul_add, smul_smul, smul_smul, mul_comm i j, add_sub_add_right_eq_sub]

assert_no_sorry exterior
end ReciprocalSeam.TerminalCorrection
