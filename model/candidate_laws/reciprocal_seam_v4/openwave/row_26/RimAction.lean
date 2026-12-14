import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Conditional scalar steps of the rim survey. The interval measurements
and the ray equations relating them to radius and volume are inputs. -/

namespace ReciprocalSeam.RimAction

/-- Per interval X is twice the integral of J plus the endpoint difference
of kJ, Y the difference of J, and Z three times the integral of vM. -/
theorem recover {R S X₁ X₂ Y₁ Y₂ Z₁ Z₂ : ℝ}
    (det : X₁*Y₂ - X₂*Y₁ ≠ 0)
    (a : Z₁ = R*X₁ + S*Y₁) (b : Z₂ = R*X₂ + S*Y₂) :
    R = (Z₁*Y₂ - Z₂*Y₁)/(X₁*Y₂ - X₂*Y₁) ∧
    S = (X₁*Z₂ - X₂*Z₁)/(X₁*Y₂ - X₂*Y₁) := by
  constructor <;> apply (eq_div_iff det).mpr <;> rw [a, b] <;> ring

theorem unique {R S R' S' X₁ X₂ Y₁ Y₂ Z₁ Z₂ : ℝ}
    (det : X₁*Y₂ - X₂*Y₁ ≠ 0)
    (a : Z₁ = R*X₁ + S*Y₁) (b : Z₂ = R*X₂ + S*Y₂)
    (a' : Z₁ = R'*X₁ + S'*Y₁) (b' : Z₂ = R'*X₂ + S'*Y₂) :
    R = R' ∧ S = S' := by
  obtain ⟨hr, hs⟩ := recover det a b
  obtain ⟨hr', hs'⟩ := recover det a' b'
  exact ⟨hr.trans hr'.symm, hs.trans hs'.symm⟩

/-- A positive recovered radius fixes the common momentum offset. -/
theorem origin {R R' α α' X₁ X₂ Y₁ Y₂ Z₁ Z₂ : ℝ}
    (det : X₁*Y₂ - X₂*Y₁ ≠ 0) (pos : 0 < R)
    (a : Z₁ = R*X₁ + R*α*Y₁) (b : Z₂ = R*X₂ + R*α*Y₂)
    (a' : Z₁ = R'*X₁ + R'*α'*Y₁) (b' : Z₂ = R'*X₂ + R'*α'*Y₂) :
    R = R' ∧ α = α' := by
  obtain ⟨hr, hs⟩ := unique det a b a' b'
  rw [← hr] at hs
  exact ⟨hr, mul_left_cancel₀ pos.ne' hs⟩

/-- When the pitch derivative of ω is v and n,z are constant across
the interval, the parenthesis on the right is the derivative of (ω n+z)/v.
Only the scalar cancellation is proved here. -/
theorem volume {t j L n d q p v v' ω z : ℝ} (speed : v ≠ 0)
    (survey : 3*t - 2*j = L - 3*n + 3*d*q)
    (slope : d = p*v'/v) (shift : p*v*q = ω*n + z) :
    3*t - 2*j = L - 3*(n - v'*(ω*n + z)/v^2) := by
  rw [survey, slope, ← shift]
  field_simp
  ring

assert_no_sorry recover
assert_no_sorry unique
assert_no_sorry origin
assert_no_sorry volume

end ReciprocalSeam.RimAction
