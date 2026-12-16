import Mathlib.LinearAlgebra.BilinearMap
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! A conditional work identity for a signed electric booking.
In normalized magnetic variables the free step is (x, y + K x) ↦ (x + J y, y).
The proof uses conservation on **all** field inputs. The registration must
supply the oriented links, incidence locality and electric normalization. -/

namespace ReciprocalSeam.RailWork

variable {E V : Type*} [AddCommGroup E] [Module ℝ E] [AddCommGroup V] [Module ℝ V]

structure Form (E V : Type*) [AddCommGroup E] [Module ℝ E] [AddCommGroup V] [Module ℝ V] where
  D : E →ₗ[ℝ] E →ₗ[ℝ] ℝ
  M : E →ₗ[ℝ] V →ₗ[ℝ] ℝ
  N : V →ₗ[ℝ] V →ₗ[ℝ] ℝ
  K : E →ₗ[ℝ] V
  J : V →ₗ[ℝ] E
  eSym : ∀ x y, D x y = D y x
  bSym : ∀ x y, N x y = N y x

namespace Form

variable (F : Form E V)

def price (x : E) (y : V) : ℝ := F.D x x + 2 * F.M x y + F.N y y

def Conserved : Prop := ∀ x y, F.price (x + F.J y) y = F.price x (y + F.K x)

/-- Twice the excess mixed coefficient over the proposed invariant. -/
def residue (x : E) (y : V) : ℝ := 2 * F.M x y + F.D x (F.J y)

/-- The proposed price is invariant when the two incidence maps are adjoints
for the pure quadratic terms and the mixed term has its canonical value. -/
theorem canonical_conserved
    (adj : ∀ x y, F.D x (F.J y) = F.N y (F.K x))
    (mixed : ∀ x y, F.residue x y = 0) : F.Conserved := by
  intro x y
  have h₀ := mixed x (F.K x)
  have h₁ := mixed (F.J y) y
  unfold residue at h₀ h₁
  simp [price, map_add]
  linarith only [h₀, h₁, adj x y, adj x (F.K x), F.eSym x (F.J y), F.bSym y (F.K x)]

theorem cross (h : F.Conserved) (x : E) (y : V) :
    F.D x (F.J y) = F.N y (F.K x) := by
  have h₀ := h x 0
  have h₁ := h 0 y
  have h₂ := h x y
  simp [price, map_add] at h₀ h₁ h₂
  linarith only [h₀, h₁, h₂, F.eSym x (F.J y), F.bSym y (F.K x)]

theorem diagonal (h : F.Conserved) (x : E) : F.residue x (F.K x) = 0 := by
  have h₀ := h x 0
  simp [price] at h₀
  unfold residue
  linarith only [h₀, F.cross h x (F.K x)]

theorem skew (h : F.Conserved) (x z : E) :
    F.residue x (F.K z) + F.residue z (F.K x) = 0 := by
  have h₀ := F.diagonal h (x + z)
  simp [residue, map_add] at h₀
  unfold residue
  have hx := F.diagonal h x
  have hz := F.diagonal h z
  unfold residue at hx hz
  linarith only [h₀, hx, hz]

/-- Staggered reversal is one sufficient condition, independent of locality. -/
theorem reversal (h : F.Conserved)
    (rev : ∀ x y, F.price x (F.K x - y) = F.price x y) (x : E) (y : V) :
    F.residue x y = 0 := by
  have h₀ := rev x 0
  have h₁ := rev x y
  simp [price, map_sub] at h₀ h₁
  unfold residue
  linarith only [h₀, h₁, F.cross h x y, F.bSym y (F.K x)]

/-- AB, BC, DE all see the same oriented common face f; BC also sees g.
Neither other link sees g. For AB and DE the two other kicks give identical
incident data. These are assumptions on the actual mixed support. -/
theorem incident_BC (h : F.Conserved) (ab bc de : E)
    (left : F.residue ab (F.K bc) = F.residue ab (F.K de))
    (right : F.residue de (F.K ab) = F.residue de (F.K bc))
    (f g : V → ℝ) (a b : ℝ)
    (support : ∀ y, F.residue bc y = a * f y + b * g y)
    (common : f (F.K ab) = f (F.K de)) (present : f (F.K ab) ≠ 0)
    (absent₁ : g (F.K ab) = 0) (absent₂ : g (F.K de) = 0)
    (opposite : g (F.K bc) ≠ 0) (y : V) : F.residue bc y = 0 := by
  have mid : F.residue bc (F.K ab) = F.residue bc (F.K de) := by
    rw [support, support, common, absent₁, absent₂]
  have h₀ : F.residue bc (F.K ab) = 0 := by
    linarith only [left, right, mid, F.skew h ab bc, F.skew h bc de, F.skew h de ab]
  rw [support, absent₁, mul_zero, add_zero] at h₀
  have ha := (mul_eq_zero.mp h₀).resolve_right present
  have h₁ := F.diagonal h bc
  rw [support, ha, zero_mul, zero_add] at h₁
  have hb := (mul_eq_zero.mp h₁).resolve_right opposite
  rw [support, ha, hb, zero_mul, zero_mul, zero_add]

/-- Electric increment δ at BC after a free update, leaving the face variable
fixed. The two signed readings bracket the free update, before the booking. -/
theorem booked (bc x : E) (y : V) (δ : ℝ) (unit : F.D bc bc = 1)
    (identified : F.residue bc y = 0) :
    F.price (x + F.J y + δ • bc) y - F.price (x + F.J y) y =
      δ * (F.D bc x + F.D bc (x + F.J y) + δ) := by
  simp [price, map_add, map_smul, unit, F.eSym x bc, F.eSym (F.J y) bc]
  unfold residue at identified
  linear_combination δ * identified

assert_no_sorry canonical_conserved
assert_no_sorry cross
assert_no_sorry diagonal
assert_no_sorry skew
assert_no_sorry reversal
assert_no_sorry incident_BC
assert_no_sorry booked

end Form
end ReciprocalSeam.RailWork
