import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NoncommRing
import Mathlib.Util.AssertNoSorry

namespace OPH.ReciprocalSeam.Temporal

/-- Sum local marks on the odd rim with alternating signs. -/
theorem invert (a b c d e : ℝ) :
    (a+e)/2 - (e+d)/2 + (d+c)/2 - (c+b)/2 + (b+a)/2 = a := by ring

/-- The two spectator terms are the rim load and occupied outward contact. -/
theorem weighted (w u v n p s b : ℝ) (entropy : s = b*p) :
    b * (w*(p + 8*(v+n)) - u*(17/2)*v) =
    w*s + b*(w*8*(v+n) - u*(17/2)*v) := by
  rw [entropy]
  ring

/-- Splitting off a subspace changes a commutator by two through-complement
terms. The identity requires no commutation between the physical terms. -/
theorem complement {A : Type*} [Ring A] (P H K : A) (h : P*P=P) :
    P*(H*K-K*H)*P =
    (P*H*P)*(P*K*P) - (P*K*P)*(P*H*P) +
    P*H*(1-P)*K*P - P*K*(1-P)*H*P := by
  have aux (X Y : A) : (P*X*P)*(P*Y*P) = P*X*P*Y*P := by
    calc
      _ = P*X*(P*P)*Y*P := by noncomm_ring
      _ = _ := by rw [h]
  rw [aux H K, aux K H]
  noncomm_ring

assert_no_sorry invert
assert_no_sorry weighted
assert_no_sorry complement

end OPH.ReciprocalSeam.Temporal
