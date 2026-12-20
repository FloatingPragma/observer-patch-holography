import Std

/-! Algebraic checks for the two-level mixing and the large-angle estimate.
The exponential, integration and statistical arguments are in METHOD.md. -/

namespace Spindle.JointContact
open Lean.Grind

section Plane

variable {F : Type} [CommRing F]

/-- Twice the traceless part has rows (h,k) and (k,-h).
Its square has a single eigenvalue. -/
theorem square (h k a b : F) :
    h*(h*a+k*b)+k*(k*a-h*b) = (h*h+k*k)*a ∧
    k*(h*a+k*b)-h*(k*a-h*b) = (h*h+k*k)*b := by grind

/-- If t is the tilt of the first eigenvector, (1,t) and
(-t,1) diagonalize the same two-level matrix. -/
theorem tilt (h k d t : F) (one : d = h+k*t) (two : k = (h+d)*t) :
    h+k*t = d ∧ k-h*t = d*t ∧ -h*t+k = d*t ∧ -k*t-h = -d := by grind

/-- The diagonal projector and its complement sum to the identity.
The coefficients are written with their common denominator. -/
theorem weights (a b e t : F) :
    (a+t*e+t*t*b)+(t*t*a-t*e+b) = (1+t*t)*(a+b) := by grind

end Plane

/-- The free generator need not commute with the drive. The large
scalar multiple of B produces xV in the integration by parts. -/
theorem commutator {R : Type} [Ring R] (X K H D V : R)
    (comm : X*K-K*X = V) :
    (H-X)*K-K*(D-X) = H*K-K*D-V := by
  rw [Ring.sub_eq_add_neg H X, Ring.sub_eq_add_neg D X, Semiring.right_distrib,
      Semiring.left_distrib, Ring.neg_mul, Ring.mul_neg]
  grind

/-- The complex linear coefficient of any doublet phase has
support bounded by its magnitude. -/
theorem support (a b c s : Rat) (unit : c*c+s*s = 1) :
    (a*c+b*s)*(a*c+b*s) ≤ a*a+b*b := by
  have sq : 0 ≤ (a*s-b*c)*(a*s-b*c) := by
    by_cases h : 0 ≤ a*s-b*c
    · exact Rat.mul_nonneg h h
    · have h' : 0 ≤ -(a*s-b*c) := by grind
      have := Rat.mul_nonneg h' h'
      grind
  have id : (a*c+b*s)*(a*c+b*s)+(a*s-b*c)*(a*s-b*c) =
      (a*a+b*b)*(c*c+s*s) := by grind
  rw [unit] at id
  grind

/-- Maximum interpolation error on an interval at the given
second derivative bound. -/
theorem interpolation (x y : Rat) : 4*x*y ≤ (x+y)*(x+y) := by
  by_cases h : x ≤ y
  · have h' : 0 ≤ y-x := by grind
    have := Rat.mul_nonneg h' h'
    grind
  · have h' : 0 ≤ x-y := by grind
    have := Rat.mul_nonneg h' h'
    grind

/-- Fibonacci counts for the two-frequency split. -/
def fib (F : Type) [CommRing F] : Nat → F
  | 0 => 0
  | 1 => 1
  | n+2 => fib F (n+1) + fib F n

/-- Keeping the exact ratio φ² still permits arbitrarily close returns.
This identity gives the residual in turns. The norm bound uses φ > 1. -/
theorem residual {F : Type} [CommRing F] (φ : F) (gold : φ*φ = φ+1) (k : Nat) :
    fib F (k+2) - φ*φ*fib F k = (1-φ)^k := by
  have step (n : Nat) : fib F (n+1)-φ*fib F n = (1-φ)^n := by
    induction n with
    | zero =>
      rw [fib, fib, Semiring.pow_zero]
      grind
    | succ n ih =>
      rw [fib, Semiring.pow_succ, ← ih]
      grind
  rw [fib, ← step k, gold]
  grind

/-- With a positive denominator q(1-q) this is the signed excess
of the expected likelihood ratio over one. For the nearest q the
two differences have opposite signs or one vanishes. -/
theorem nearest {F : Type} [CommRing F] (p q r : F) :
    p*r*(1-q)+(1-p)*(1-r)*q-q*(1-q) = (p-q)*(r-q) := by grind

/-- Both terms in the cross covariance use the same corner covariance
entry K. Clear the electric variance denominator. -/
theorem orthogonal {F : Type} [CommRing F] (v K : F) :
    (1-v)*(v*K)*6 - v*(1-v)*K*6 = 0 := by grind

section Station

/-- A transfer changes the local load. On an odd total this
also exchanges the hands, so exclude such a change here. -/
def stays (a b x : Nat) : Prop :=
  a ≤ 2 ∧ b ≤ 2 ∧ (a+b)/2 ≤ x ∧ x ≤ (a+b+1)/2 ∧
  ((a+b)%2 = 1 → x = a)

/-- The only remaining change consumes a vacancy and a double. -/
theorem consumes (a b x : Nat) (h : stays a b x) (changed : x ≠ a) :
    x = 1 ∧ a ≠ 1 ∧ ((a = 0 ∧ b = 2) ∨ (a = 2 ∧ b = 0)) := by
  unfold stays at h
  omega

/-- A finite sequence of local contacts without an exchange.
Count contact changes even if the detector groups several contacts. -/
inductive Resident : Nat → Nat → Nat → Prop
  | start (a : Nat) : Resident a a 0
  | step {a u v b k : Nat} (path : Resident a u k) (repair : stays u b v) :
      Resident a v (k + if v = u then 0 else 1)

/-- At most one active sign in a whole stretch without an exchange. -/
theorem one_change {a v k : Nat} (h : Resident a v k) :
    (k = 0 ∧ a = v) ∨ (k = 1 ∧ v = 1 ∧ a ≠ 1) := by
  induction h with
  | start => omega
  | @step u v b k _ repair ih =>
    by_cases same : v = u
    · rw [if_pos same]
      omega
    · have change := consumes u b v repair same
      rw [if_neg same]
      omega

/-- With an odd input, reversing the reply exchanges the hand
in exactly one of the two assignments. -/
theorem reply (a b : Nat) (ha : a ≤ 2) (hb : b ≤ 2) (odd : (a+b)%2 = 1) :
    (a = (a+b)/2 ∧ a ≠ (a+b+1)/2) ∨ (a ≠ (a+b)/2 ∧ a = (a+b+1)/2) := by
  omega

end Station

end Spindle.JointContact
