import Init

/-!
The local interchange sign on an arbitrary memory input and scalar checks
for the probability and energy bounds. PROOF.md and WORK.md give the
hypotheses and connect these identities with the observer readings.
-/

namespace ReciprocalSeam.Guide.Interchange

/-- Two visits to each of three pairwise anticommuting ports in
cyclic order. The minus operation can be applied to an entangled input. -/
theorem crossing {V : Type} (a b c neg : V → V)
    (aa : ∀ x, a (a x) = x) (bb : ∀ x, b (b x) = x)
    (cc : ∀ x, c (c x) = x) (nn : ∀ x, neg (neg x) = x)
    (ab : ∀ x, a (b x) = neg (b (a x)))
    (ac : ∀ x, a (c x) = neg (c (a x)))
    (bc : ∀ x, b (c x) = neg (c (b x)))
    (cn : ∀ x, c (neg x) = neg (c x)) (x : V) :
    c (b (a (c (b (a x))))) = neg x := by
  rw [ac, ab, aa, cn, nn, bc, bb, cn, cc]

/-- Retracing the occupied transfers gives no memory sign. -/
theorem retrace {V : Type} (a b c : V → V)
    (aa : ∀ x, a (a x) = x) (bb : ∀ x, b (b x) = x)
    (cc : ∀ x, c (c x) = x) (x : V) :
    a (b (c (c (b (a x))))) = x := by rw [cc, bb, aa]

open Lean.Grind
variable {F : Type} [CommRing F]

/-- Write the product of three Pauli operations as i d I + v·σ.
Here r is the squared norm of v. The two parts of the difference
amplitude give probability d², independent of the memory input. -/
theorem volumeTest (d r : F) (unit : d^2 + r = 1) :
    d^4 + d^2*r = d^2 := by grind

/-- Sum of three difference probabilities, multiplied by two.
s is the scalar part of the one-label operation. -/
theorem threeDirections (s x y z : F)
    (unit : s^2+x^2+y^2+z^2 = 1) :
    (1+s^2+x^2)+(1+s^2+y^2)+(1+s^2+z^2) = 2*(2+s^2) := by grind

/-- Complete the oscillator square after setting aside a uniform
gap d per quantum. Multiply by w-d. Apply to each real component. -/
theorem frequency (w d b a : F) :
    (w-d)*(w*(b+a)^2-d*b^2)+d*w*a^2 = ((w-d)*b+w*a)^2 := by grind

/-- A terminal probability is the mixture of the two independently
propagated signs when orthogonal exchange sectors remain unresolved. -/
theorem mixture (p m x y : F) (unit : p+m = 1) :
    p*x+m*y = y+p*(x-y) := by
  have h : m = 1-p := by grind
  rw [h]
  grind

/-- The first preparation can only succeed if the affected modes
are vacant. Here s is their amplitude and r the refusal rate. -/
theorem edgeAllowance (s r : F) :
    r-(1-s)*(1+s) = s^2-(1-r) := by grind

/-- Sum a link loss over the six placements. The six weights are
the squared norms on the placements and p is their sum. -/
theorem sixCycle (a b c d e f p k : F) (unit : a+b+c+d+e+f = p) :
    k*(a+b)+k*(b+c)+k*(c+d)+k*(d+e)+k*(e+f)+k*(f+a) = 2*k*p := by
  rw [← unit]
  grind

/-- After clearing denominators the exchange loss on one link is
at most its coefficient times the endpoint weights. -/
theorem edgeLoss (x y coefficient cap : Int)
    (pos : 0 ≤ coefficient) (bound : coefficient ≤ cap) :
    coefficient*(2*x*y) ≤ cap*(x^2+y^2) := by
  have square : ∀ a : Int, 0 ≤ a*a := by
    intro a
    rcases Int.le_total 0 a with h | h
    · exact Int.mul_nonneg h h
    · have h₁ : 0 ≤ -a := by omega
      have h₂ := Int.mul_nonneg h₁ h₁
      grind
  have first : 2*x*y ≤ x^2+y^2 := by
    have h := square (x-y)
    grind
  have sum : 0 ≤ x^2+y^2 := by
    have hx := square x
    have hy := square y
    grind
  exact Int.le_trans (Int.mul_le_mul_of_nonneg_left first pos)
    (Int.mul_le_mul_of_nonneg_right bound sum)

end ReciprocalSeam.Guide.Interchange
