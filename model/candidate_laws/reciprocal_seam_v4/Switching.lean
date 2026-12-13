import Mathlib.Algebra.Star.Basic
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NoncommRing
import Mathlib.Util.AssertNoSorry

/-! One complete period on equal-charge inputs. Strip the common electric
and exchange phases first. A acts before B. Reversing that order reverses
the sign of the commutator in the conserved reading. -/
namespace ReciprocalSeamV4.Switching

variable {R : Type*} [Ring R]

private theorem product {X Y : R} (x : X*X = -1) (y : Y*Y = -1) :
    ((1+Y)*(1+X))*((1-X)*(1-Y)) = 2*(2*1) := by
  have h : (1+X)*(1-X) = 1+1 := by noncomm_ring [x]
  calc
    _ = (1+Y) * ((1+X)*(1-X)) * (1-Y) := by simp only [mul_assoc]
    _ = 2*(2*1) := by rw [h]; simp only [two_mul]; noncomm_ring [y]

/-- Within a A + b B + c i(BA-AB), up to a constant, take as input
the two zero drifts for equal-charge tags at 0 and 12. For A on 16–12
then B on 0–16, the separate drifts in the three terms are
(-1/2,0,1) and (3/4,-1/2,-1/2). The probes fix the relative weights. -/
theorem weights {a b c : R} (cancel : ∀ x y : R, 2*x = 2*y → x = y)
    (at0 : a = c+c) (at12 : a+a+a = b+b+(c+c)) :
    a = b ∧ 2*c = a := by
  rw [← at0] at at12
  exact ⟨cancel a b (by rw [two_mul, two_mul]; exact add_right_cancel at12),
    by rw [two_mul, at0]⟩

variable [StarRing R]

/-- The swaps are self-adjoint involutions. The imaginary unit is central
and doubling is injective, as for complex matrices. The two definitions
are written with denominators cleared. The invariant is per full period. -/
theorem cycle {A B i T N : R}
    (a : A*A = 1) (b : B*B = 1) (sa : star A = A) (sb : star B = B)
    (ii : i*i = -1) (si : star i = -i) (central : ∀ x, i*x = x*i)
    (cancel : ∀ x y : R, 2*x = 2*y → x = y)
    (step : 2*T = (1+i*B)*(1+i*A))
    (read : 2*N = 2*(A+B) + i*(B*A-A*B)) :
    T * star T = 1 ∧ star T * T = 1 ∧
    i*N = T - star T ∧ N*T = T*N := by
  have pair (x y : R) : (i*x)*(i*y) = -(x*y) := by
    rw [← mul_assoc, mul_assoc i x i, ← central x, ← mul_assoc, ii]
    noncomm_ring
  have adj : 2 * star T = (1-i*A)*(1-i*B) := by
    have h := congrArg star step
    simp only [star_mul, star_add, star_ofNat, star_one, sa, sb, si,
      mul_neg, ← central A, ← central B] at h
    rw [sub_eq_add_neg, sub_eq_add_neg, ← h]
    noncomm_ring
  have x : (i*A)*(i*A) = -1 := by rw [pair, a]
  have y : (i*B)*(i*B) = -1 := by rw [pair, b]
  have unit (u v : R) (h : (2*u)*(2*v) = 2*(2*1)) : u*v = 1 := by
    apply cancel
    apply cancel
    calc
      _ = (2*u)*(2*v) := by simp only [two_mul]; noncomm_ring
      _ = 2*(2*1) := h
  have right : T * star T = 1 := by
    apply unit
    rw [step, adj]
    exact product x y
  have left : star T * T = 1 := by
    apply unit
    rw [adj, step]
    simpa only [sub_eq_add_neg, neg_neg] using
      (product (X := -(i*B)) (Y := -(i*A)) (by rw [neg_mul_neg, y]) (by rw [neg_mul_neg, x]))
  have id : i*N = T - star T := by
    apply cancel
    calc
      _ = i*(2*N) := by simp only [two_mul, mul_add]
      _ = 2*(i*A + i*B) + ((i*B)*(i*A) - (i*A)*(i*B)) := by
        rw [read, pair, pair, mul_add, ← mul_assoc i i, ii]
        simp only [two_mul]
        noncomm_ring
      _ = 2*T - 2*star T := by rw [step, adj]; noncomm_ring
      _ = _ := by noncomm_ring
  refine ⟨right, left, id, ?_⟩
  have eq : i*(N*T) = i*(T*N) := by
    calc
      _ = (T - star T)*T := by rw [← mul_assoc, id]
      _ = T*(T - star T) := by rw [sub_mul, mul_sub, left, right]
      _ = _ := by rw [← id, ← mul_assoc, ← central T, mul_assoc]
  simpa only [← mul_assoc, ii, one_mul, neg_mul, neg_inj] using congrArg (i * ·) eq

/-- A terminal comparison of 2-N gives the same mean after a cycle.
Multiplying the reading by the common factor 6g preserves agreement. -/
theorem work {N T : R} (u : star T * T = 1) (c : N*T = T*N) :
    star T * (2-N) * T = 2-N := by
  rw [mul_assoc, sub_mul, c, mul_sub, two_mul, mul_add, ← mul_assoc, u]
  rw [one_mul, one_add_one_eq_two]

/-- Charged comparison. For w² = g²+t² take C = cos w, s = sin(w)/w,
P = cos(g+t) and Q = sin(g+t). The two normalisations and the strict
sine comparison are hypotheses. The resulting determinant cannot vanish. -/
theorem charged {C s g t P Q : ℝ}
    (line : C^2 + (g^2+t^2)*s^2 = 1) (phase : P^2+Q^2 = 1)
    (hg : 0 < g) (hs : 0 < s) (gap : Q < (g+t)*s) :
    let uR := P*C+Q*t*s
    let uI := P*t*s-Q*C
    let vR := Q*g*s
    let vI := P*g*s
    let det := ((uR-1)*(1+uR-vR)+uI*(uI-vI))/2
    det = (g*s/2)*(Q-(g+t)*s) ∧ det < 0 := by
  dsimp
  have identity :
      ((P*C+Q*t*s-1)*(1+(P*C+Q*t*s)-Q*g*s)+(P*t*s-Q*C)*(P*t*s-Q*C-P*g*s))/2 =
        (g*s/2)*(Q-(g+t)*s) := by
    calc
      _ = ((P^2+Q^2)*(C^2+(g^2+t^2)*s^2 - g*(g+t)*s^2) - 1 + Q*g*s)/2 := by ring
      _ = _ := by rw [line, phase]; ring
  exact ⟨identity, identity.trans_lt
    (mul_neg_of_pos_of_neg (half_pos (mul_pos hg hs)) (sub_neg.mpr gap))⟩

assert_no_sorry charged
assert_no_sorry cycle
assert_no_sorry weights
assert_no_sorry work
end ReciprocalSeamV4.Switching
