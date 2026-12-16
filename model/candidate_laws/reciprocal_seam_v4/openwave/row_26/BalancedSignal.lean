import Mathlib.Data.Real.Basic
import Mathlib.Logic.Relation
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Receiver energy from two electric stops and independent hop and odd comparisons.
The normalized field price, isolated two-order contact and signed rate law
are premises. A stop with no transition cannot calibrate the price. -/

namespace ReciprocalSeam.BalancedSignal

noncomputable def work (χ e j u : ℝ) := χ * j * (2*e + j - u)

theorem faces (χ e j l r : ℝ) :
    χ * (((e+j)^2/2-l*(e+j)) + ((-e-j)^2/2-r*(-e-j))
         - (e^2/2-l*e) - ((-e)^2/2-r*(-e))) = work χ e j (l-r) := by
  unfold work
  ring

/-- The price difference measured using the odd comparison, for a sharp start. -/
theorem odd (o g p d : ℝ) (hg : g ≠ 0) (rate : o = 1/2 - p*d/g) :
    2*g*(o-1/2) = -p*(2*d) := by
  rw [rate]
  field_simp
  ring

theorem balance (χ e j u p o g : ℝ)
    (contact : 2*g*(o-1/2) = -p*(χ*j*(2*e+j))) :
    p*work χ e j u + 2*g*(o-1/2) = -(p*χ*j)*u := by
  rw [contact]
  unfold work
  ring

theorem balanced_iff (χ e j u p o g : ℝ) (responds : p*χ*j ≠ 0)
    (contact : 2*g*(o-1/2) = -p*(χ*j*(2*e+j))) :
    p*work χ e j u + 2*g*(o-1/2) = 0 ↔ u = 0 := by
  rw [balance χ e j u p o g contact, mul_eq_zero]
  exact or_iff_right (neg_ne_zero.mpr responds)

/-- Which price argument would balance the receiver if the electric square
in the comparison used an arbitrary input x? -/
theorem unique_argument (χ e j u p x : ℝ) (responds : p*χ*j ≠ 0) :
    p*work χ e j u - p*(χ*j*(2*x+j)) = 0 ↔ x = (e+(e-u))/2 := by
  have h : p*work χ e j u - p*(χ*j*(2*x+j)) = (p*χ*j)*(2*e-u-2*x) := by
    unfold work
    ring
  rw [h, mul_eq_zero, or_iff_right responds]
  constructor <;> intro a <;> linarith only [a]

/-- Any two diagonal prices paying the same exchange on every responding
edge differ by a constant along each connected preparation class. -/
theorem offset {α : Type*} (R : α → α → Prop) (P Q : α → ℝ)
    (tested : ∀ a b, R a b → ∃ p w : ℝ, p ≠ 0 ∧
       p * (P b - P a) + w = 0 ∧ p * (Q b - Q a) + w = 0)
    {x y : α} (path : Relation.ReflTransGen R x y) :
    P y - Q y = P x - Q x := by
  induction path with
  | refl => rfl
  | @tail a b _ edge ih =>
    obtain ⟨p,w,hp,h₁,h₂⟩ := tested a b edge
    have d : P b - P a = Q b - Q a :=
      mul_left_cancel₀ hp (by linarith only [h₁,h₂])
    linarith only [d,ih]

/-- Pairing the launch jump with its opposite after two electric stops. -/
theorem pulse (χ j a b : ℝ) :
    work χ 0 j 0 + work χ b (-j) (b-a) = χ*j*(2*j-a-b) := by
  unfold work
  ring

/-- Recover the two signs of a calibrated BK launch from the first face pair. -/
theorem early (t u l r : ℝ)
    (left : l = 6 + (t-u)/3) (right : r = 3 - (8*t+4*u)/3) :
    4*t = 4*l-r-21 ∧ 4*u = 51-8*l-r := by
  constructor <;> linarith only [left,right]

/-- Only the first two changes at the reference launch are used. -/
theorem pilot (a b : ℝ) (first : 6*a-3*b=3)
    (second : (241/27)*a-(160/27)*b=3) :
    a=1 ∧ b=1 := by
  constructor <;> linarith only [first,second]

assert_no_sorry pulse
assert_no_sorry early
assert_no_sorry pilot
assert_no_sorry faces
assert_no_sorry odd
assert_no_sorry balance
assert_no_sorry balanced_iff
assert_no_sorry unique_argument
assert_no_sorry offset

end ReciprocalSeam.BalancedSignal
