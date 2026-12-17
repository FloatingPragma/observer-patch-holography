import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Scalar steps for inferring a static vacuum from clocks and light.
The geometry, areal calibration, tidal measurements and smooth domain
belong to the hypotheses of the spacetime argument. -/
namespace ReciprocalSeamV4.CapEcho

/-- Lapse q and half the derivative of c times round trip with respect
to areal radius give the radial coefficient b of the metric. -/
theorem radial (q b d s : ℝ) (rate : q^2 = 1-s)
    (ray : b = q^2*d^2) (echo : d*(1-s)=1) : b*(1-s)=1 := by
  rw [ray,rate]
  rw [show (1-s)*d^2*(1-s)=(d*(1-s))^2 by ring, echo, one_pow]

/-- At fixed lapse, increasing the spatial radial factor separates echoes.
Here t is artanh x, and a is the excess in the radial line element at x=1. -/
theorem separate (a x t : ℝ) (pos : 0<a) (delay : x<t) :
    2*t < 2*(t+a*(t-x)) := by
  linarith [mul_pos pos (sub_pos.mpr delay)]

/-- Recover a pair of bearings' cosine from their optical separation
u = cosh(distance/R), rates p and q, and areal radius fractions x and y. -/
theorem angle (p q u x y v : ℝ) (law : p*q*u=1-x*y*v)
    (other : ℝ) (same : p*q*u=1-x*y*other) (nx : x≠0) (ny : y≠0) :
    v=other := by
  apply mul_left_cancel₀ (mul_ne_zero nx ny)
  linarith

/-- Apply to each scalar entry of the difference of two tidal forms.
The boost speed and factors of two are absorbed in the coefficients.
The four-velocities are unnormalized after dividing out gamma squared. -/
theorem ten (c i j k ii jj kk ij ik jk : ℝ)
    (h0 : c=0)
    (p : c+i+ii=0) (m : c-i+ii=0)
    (u : c+j+jj=0) (v : c-j+jj=0)
    (r : c+k+kk=0) (s : c-k+kk=0)
    (a : c+i+j+ii+jj+ij=0) (b : c+i+k+ii+kk+ik=0)
    (d : c+j+k+jj+kk+jk=0) :
    c=0 ∧ i=0 ∧ j=0 ∧ k=0 ∧ ii=0 ∧ jj=0 ∧ kk=0 ∧ ij=0 ∧ ik=0 ∧ jk=0 := by
  refine ⟨h0,?_,?_,?_,?_,?_,?_,?_,?_,?_⟩
  all_goals linarith

/-- Polarisation of the last two velocity slots gives antisymmetry
in those slots. With the original pair symmetries the three cyclic
terms in the algebraic Bianchi identity then coincide. -/
theorem cyclic (a b c : ℝ) (ab : a=b) (ac : a=c) (h : a+b+c=0) : a=0 := by
  linarith

assert_no_sorry radial
assert_no_sorry separate
assert_no_sorry angle
assert_no_sorry ten
assert_no_sorry cyclic
end ReciprocalSeamV4.CapEcho
