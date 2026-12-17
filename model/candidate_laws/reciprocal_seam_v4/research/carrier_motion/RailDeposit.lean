import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeamV4.RailDeposit

/-- Geometry of a static spherical exterior at one surveyed radius.
u is GM/c², a is areal radius, d is the reciprocal squared de Sitter
length and b is the derivative of areal radius in proper radial distance. -/
def exterior (a d u b : ℝ) : Prop :=
  b^2 = 1 - d*a^2 - 2*u/a

/-- The measured area derivative per proper volume, s, determines the
mass length when the stated radial law is imposed. -/
theorem inverse (a d u b s : ℝ) (ha : a ≠ 0)
    (ext : exterior a d u b) (slope : a*s = 2*b) :
    u = a/2 * (1 - d*a^2 - (a*s/2)^2) := by
  unfold exterior at ext
  field_simp at ext
  rw [slope]
  linarith

/-- At equal observed radius the common vacuum term cancels. -/
theorem contrast (a d u v b e : ℝ) (ha : a ≠ 0)
    (first : exterior a d u b) (second : exterior a d v e) :
    v-u = a/2*(b^2-e^2) := by
  unfold exterior at *
  field_simp at first second
  linarith

/-- Supplying G and angular area does not supply b. -/
theorem alternatives (a d b e : ℝ) (ha : 0 < a)
    (h0 : 0 < e) (h1 : e < b) (h2 : b^2 ≤ 1-d*a^2) :
    ∃ u v, 0 ≤ u ∧ u < v ∧ exterior a d u b ∧ exterior a d v e := by
  refine ⟨a / 2 * (1-d*a^2-b^2), a / 2 * (1-d*a^2-e^2),
    mul_nonneg (by linarith) (by linarith), ?_, ?_, ?_⟩
  · apply mul_lt_mul_of_pos_left _ (by linarith)
    nlinarith
  · unfold exterior
    field_simp
    ring
  · unfold exterior
    field_simp
    ring

/-- At the cosmological horizon a measured area fraction lost from
the empty horizon has a different inverse. -/
theorem horizon (r d u x : ℝ) (hr : r ≠ 0)
    (root : exterior r d u 0) (lost : x = 1 - d*r^2) :
    u = r*x/2 := by
  unfold exterior at root
  field_simp at root
  rw [lost]
  linarith

/-- A linear probe measures the same difference on every background.
D is its calibrated map and e the source reading. -/
theorem pulse (D : ℝ → ℝ) (e p : ℝ)
    (lin : ∀ x y, D (x+y) = D x + D y) :
    D (e+p) - D e = D p := by
  rw [lin]
  ring

assert_no_sorry inverse
assert_no_sorry contrast
assert_no_sorry alternatives
assert_no_sorry horizon
assert_no_sorry pulse

end ReciprocalSeamV4.RailDeposit
