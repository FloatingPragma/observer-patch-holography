import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Comparisons of signed readings at the ends of two finite trees.
The choice of contrasts and the interpretation of ties are explicit inputs. -/

namespace ReciprocalSeamV4.BoundaryRuler

/-- Two choices at a fork, for any fixed incoming drop. -/
noncomputable def children (v : ℝ) : ℝ × ℝ := (v/2 + (1-|v|/2), v/2 - (1-|v|/2))

theorem choices (v a b : ℝ) (hv : v = -1 ∨ v = 0 ∨ v = 1)
    (ha : a = -1 ∨ a = 0 ∨ a = 1) (hb : b = -1 ∨ b = 0 ∨ b = 1)
    (balance : a+b = v) (awake : a ≠ 0 ∨ b ≠ 0) :
    (a,b) = children v ∨ (b,a) = children v := by
  rcases hv with rfl|rfl|rfl <;> rcases ha with rfl|rfl|rfl <;>
    rcases hb with rfl|rfl|rfl <;> norm_num [children] at *

/-- The half split has zero product on average with each earlier
reading x. Its square is unchanged by the choice of order. -/
theorem split (x v : ℝ) :
    let a := (children v).1
    let b := (children v).2
    (a+b)/2 = v/2 ∧
    (x*((a-b)/2) + x*((b-a)/2))/2 = 0 ∧
    ((a-b)/2)^2 = (1-|v|/2)^2 := by
  dsimp [children]
  exact ⟨by ring, by ring, by ring⟩

/-- With uniform incoming drops the two choices give a uniform
outgoing drop, an edge of length one and a squared half split of 3/4. -/
theorem units (f : ℝ → ℝ) :
    let F := fun v => f (children v).1 + f (children v).2
    let H := fun v => (1-|v|/2)^2
    (F (-1) + F 0 + F 1)/6 = (f (-1)+f 0+f 1)/3 ∧
    (3/2 : ℝ) * (((-1)^2 + 0^2 + 1^2)/3) = 1 ∧
    (3/2 : ℝ) * ((H (-1) + H 0 + H 1)/3) = 3/4 := by
  norm_num [children]
  ring

theorem extend (d g h i : ℝ) (mid : h+i+d = 3*g) :
    h = (3*g-d)/2 + (h-i)/2 ∧ i = (3*g-d)/2 - (h-i)/2 := by
  constructor <;> linarith

/-- Two local charts place H,I on opposite sides of the overlap.
The argument w is the inner product of the half splits. -/
theorem mirrors (a b w : ℝ)
    (ha : a = 55/4 - 2*w) (hb : b = 55/4 + 2*w)
    (space : w = 3/4 ∨ w = -(3/4)) :
    (a = 49/4 ∧ b = 61/4) ∨ (a = 61/4 ∧ b = 49/4) := by
  rcases space with h|h
  · left; constructor <;> linarith
  · right; constructor <;> linarith

/-- A single profile can reject both identifications despite errors. -/
theorem distinct (a b x y : ℝ)
    (hx : |x-a| ≤ 1/25) (hy : |y-b| ≤ 1/25)
    (gap : 2/25 < abs (|x| - |y|)) : |a| ≠ |b| := by
  intro same
  have left := abs_sub_abs_le_abs_sub x a
  have right := abs_sub_abs_le_abs_sub y b
  have l := abs_sub_abs_le_abs_sub a x
  have r := abs_sub_abs_le_abs_sub b y
  rw [abs_sub_comm a x] at l
  rw [abs_sub_comm b y] at r
  apply (not_le.mpr gap)
  rw [abs_le]
  constructor <;> linarith

/-- If AH,AI have the local three-space ratio, comoving prompt
pulses in flat noncontracting expansion must resolve at least this ratio.
The premise is the squared inequality on mean conformal speeds. -/
theorem clock (t T : ℝ) (ht : 0 < t) (hT : 0 ≤ T)
    (optics : 61*t^2 ≤ 49*T^2) : 11/10*t < T := by
  by_contra! he
  nlinarith only [optics, mul_nonneg (sub_nonneg.mpr he)
    (show 0 ≤ 11/10*t + T by linarith), sq_pos_of_pos ht]

/-- In the ambient model for a sphere or a hyperboloid, equal
distances give equal pairings. Subtract the two records. -/
theorem chord {V : Type*} [Sub V] (B : V → V → ℝ)
    (left : ∀ p q x, B (p-q) x = B p x - B q x)
    (right : ∀ p x y, B p (x-y) = B p x - B p y)
    (p q x y : V) (hp : B p x = B p y) (hq : B q x = B q y) :
    B p (x-y) = 0 ∧ B (p-q) (x-y) = 0 := by
  rw [left, right, right, hp, hq]
  simp

theorem mixed (x y d c : ℝ) (h : |c| ≤ d) :
    -d * (x^2+y^2) ≤ 2*c*x*y := by
  obtain ⟨lo,hi⟩ := abs_le.mp h
  have p := mul_nonneg (show 0 ≤ d+c by linarith) (sq_nonneg (x+y))
  have q := mul_nonneg (show 0 ≤ d-c by linarith) (sq_nonneg (x-y))
  nlinarith only [p,q]

/-- Four positive unit chords in one tangent space would span a
positive four-plane, even for small errors in the six pairings. -/
theorem positive (x y z w a b c d e f δ : ℝ)
    (ha : |a| ≤ δ) (hb : |b| ≤ δ) (hc : |c| ≤ δ)
    (hd : |d| ≤ δ) (he : |e| ≤ δ) (hf : |f| ≤ δ)
    (resolves : 3*δ < 1) (live : 0 < x^2+y^2+z^2+w^2) :
    0 < x^2+y^2+z^2+w^2 + 2*a*x*y + 2*b*x*z + 2*c*x*w +
        2*d*y*z + 2*e*y*w + 2*f*z*w := by
  have p := mul_pos (sub_pos.mpr resolves) live
  nlinarith only [p, mixed x y δ a ha, mixed x z δ b hb, mixed x w δ c hc,
    mixed y z δ d hd, mixed y w δ e he, mixed z w δ f hf]

/-- A scalar port displacement has equal increments on repeated
ports and opposite increments on their reverses. Two interior
balances in the end survey force all nine readings up to scale. -/
theorem common (a b c d e f g h i : ℝ)
    (origin : c = 0) (ab : b-a = d-c) (de : e-d = c-b)
    (bf : f-b = g-d) (gh : h-g = d-c) (gi : i-g = b-c)
    (atB : a+c+f = 3*b) (atC : b+d = 2*c) :
    a = -2*d ∧ b = -d ∧ e = 2*d ∧ f = -d ∧ g = d ∧ h = 2*d ∧ i = 0 := by
  exact ⟨by linarith, by linarith, by linarith, by linarith,
    by linarith, by linarith, by linarith⟩

theorem noPlacement (d : ℝ) (live : d ≠ 0) :
    -2*d - (-d) ≠ 2*d - 0 ∧ -2*d - (-d) ≠ -(2*d - 0) := by
  constructor <;> intro h <;> apply live <;> linarith

theorem oppositeOrder (a b f g w : ℝ)
    (aa : a = 55/4 - 2*w) (bb : b = 55/4 + 2*w)
    (ff : f = 55/4 + 2*w) (gg : g = 55/4 - 2*w) :
    a > b ↔ f < g := by
  constructor <;> intro h <;> linarith

/-- Any statistic of a common reading agrees on the two preparations.
The conclusion needs no regularity assumption on the reader. -/
theorem mixture {X Y : Type*} (left right : X) (x y : Y)
    (same : left = right) (different : x ≠ y) :
    ¬ ∃ read : X → Y, read left = x ∧ read right = y := by
  rintro ⟨read, hx, hy⟩
  exact different (hx.symm.trans ((congrArg read same).trans hy))

assert_no_sorry choices
assert_no_sorry split
assert_no_sorry units
assert_no_sorry extend
assert_no_sorry mirrors
assert_no_sorry distinct
assert_no_sorry clock
assert_no_sorry chord
assert_no_sorry mixed
assert_no_sorry positive
assert_no_sorry common
assert_no_sorry noPlacement
assert_no_sorry oppositeOrder
assert_no_sorry mixture

end ReciprocalSeamV4.BoundaryRuler
