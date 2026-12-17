import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Data.Complex.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! One measured current is a finite difference of two contrasts.
All path contributions below are divided by the same nonzero transfer.
A separate clock calibration is needed to divide a displacement by time. -/

namespace ReciprocalSeamV4.FreeCurrent
open Complex
open scoped InnerProductSpace

/-- In a single contact, the forward and reverse crossings see
opposite phases. The other histories, including the two stays, cancel. -/
theorem quarterTurns (other forward reverse : ℂ) :
    (-I * (other + I * forward - I * reverse)).re -
    (-I * (other - I * forward + I * reverse)).re =
    2 * (forward.re - reverse.re) := by
  simp [Complex.mul_re, Complex.mul_im]
  ring

/-- The resulting current is also the change at the second end. -/
theorem change (stay forward reverse : ℂ) :
    (stay + forward).re - (stay + reverse).re = forward.re - reverse.re := by
  simp

/-- Applies to any scalar reading, including a station question
or one coordinate in either receiver's frame. -/
theorem transport {ι : Type*} [Fintype ι] [DecidableEq ι]
    (w z f : ι → ℝ) (a b : ι) (J : ℝ)
    (step : ∀ i, z i = w i + (if i = b then J else 0) - (if i = a then J else 0)) :
    ∑ i, z i * f i = (∑ i, w i * f i) + J * (f b - f a) := by
  simp_rw [step, sub_mul, add_mul, ite_mul, zero_mul]
  simp only [Finset.sum_sub_distrib, Finset.sum_add_distrib,
    Finset.sum_ite_eq', Finset.mem_univ, if_true]
  ring

theorem accumulate (f j : ℕ → ℝ) (n : ℕ)
    (h : ∀ i < n, f (i+1) = f i + j i) :
    f n = f 0 + ∑ i ∈ Finset.range n, j i := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [h n (Nat.lt_succ_self _), ih (fun i hi => h i (Nat.lt_succ_of_lt hi)),
      Finset.sum_range_succ, add_assoc]

section Gram
variable {V : Type*} [NormedAddCommGroup V] [InnerProductSpace ℝ V]

/-- All four one-copy offsets disappear even for signed weights. -/
theorem steps (a b c d : V) (r s t u : ℝ) :
    (‖b-c‖^2+s+t) + (‖a-d‖^2+r+u) -
    (‖a-c‖^2+r+t) - (‖b-d‖^2+s+u) =
    2 * ⟪b-a, d-c⟫_ℝ := by
  simp only [norm_sub_sq_real, inner_sub_left, inner_sub_right]
  ring

end Gram

/-- The four exact centres admit no nonzero constant linear reading.
The first is the origin, the last is the second basis vector.
Clear the common denominator 185 of the two middle centres. -/
theorem span (x y z : ℝ)
    (atSix : 92*x-16*y+60*z=0) (atEleven : 19*x+54*y+54*z=0)
    (atSixteen : y=0) : x=0 ∧ y=0 ∧ z=0 := by
  refine ⟨?_, atSixteen, ?_⟩ <;> linarith

/-- The order is read from the enrolled contacts. A mark may stay
or cross at a visit to B. No other contact meets its support so far. -/
inductive Site where
  | B | F | A | C
  deriving DecidableEq
open Site

def may (peer here next : Site) : Prop :=
  here = next ∨ (here = B ∧ next = peer) ∨ (here = peer ∧ next = B)

def route (x y z : Site) : Prop := may F B x ∧ may A x y ∧ may C y z

def earlier (z : Site) : Site × Site :=
  match z with
  | F => (F,F)
  | A => (B,A)
  | _ => (B,B)

def readB (x y z : Site) : Site :=
  if x ≠ B then F else if y ≠ B then A else if z ≠ B then C else B

/-- Independently recover the final site from B's three answers and
the first two sites from the terminal answer. -/
theorem agreement (x y z : Site) (h : route x y z) :
    readB x y z = z ∧ earlier z = (x,y) := by
  cases x <;> cases y <;> cases z <;> simp_all [route, may, readB, earlier]

def present (x : Site) : Bool := decide (x = B)

/-- With any one of the three questions removed, no decoder of
the remaining two answers can recover every compatible exit. -/
theorem omissions (d : Bool → Bool → Site) :
    (¬ ∀ x y z, route x y z → d (present y) (present z) = z) ∧
    (¬ ∀ x y z, route x y z → d (present x) (present z) = z) ∧
    (¬ ∀ x y z, route x y z → d (present x) (present y) = z) := by
  refine ⟨?_, ?_, ?_⟩
  · intro h
    have h₁ := h F F F (by simp [route, may])
    have h₂ := h B A A (by simp [route, may])
    exact Site.noConfusion (h₁.symm.trans h₂)
  · intro h
    have h₁ := h B A A (by simp [route, may])
    have h₂ := h B B C (by simp [route, may])
    exact Site.noConfusion (h₁.symm.trans h₂)
  · intro h
    have h₁ := h B B C (by simp [route, may])
    have h₂ := h B B B (by simp [route, may])
    exact Site.noConfusion (h₁.symm.trans h₂)

/-- A later test of A separates the two preparations. In eighths of
the amplitude the histories at F and A cancel, and B is in quadrature. -/
theorem laterReading (u v w : ℂ)
    (hu : u = -2+2*I) (hv : v = 2-2*I) (hw : w = -1-I) :
    normSq (u+v+w) = 2 ∧ normSq u + normSq (v+w) = 18 ∧
    normSq u + normSq v + normSq w = 18 := by
  subst u
  subst v
  subst w
  norm_num [normSq_apply, Complex.mul_re, Complex.mul_im]

/-- Three independently nonzero transfers preserve the independence
of the corresponding station directions. -/
theorem scaled (f a c x y z : ℝ) (hf : f ≠ 0) (ha : a ≠ 0) (hc : c ≠ 0)
    (h : f*x = 0 ∧ a*y = 0 ∧ c*z = 0) : x=0 ∧ y=0 ∧ z=0 :=
  ⟨(mul_eq_zero.mp h.1).resolve_left hf,
   (mul_eq_zero.mp h.2.1).resolve_left ha,
   (mul_eq_zero.mp h.2.2).resolve_left hc⟩

assert_no_sorry agreement
assert_no_sorry omissions
assert_no_sorry laterReading
assert_no_sorry scaled
assert_no_sorry quarterTurns
assert_no_sorry change
assert_no_sorry transport
assert_no_sorry accumulate
assert_no_sorry steps
assert_no_sorry span

end ReciprocalSeamV4.FreeCurrent
