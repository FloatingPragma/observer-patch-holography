import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.FieldSimp
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeamV4.Beacon

/-- The two contrasts divide out any common offset and nonzero gain. -/
theorem ratio (a b u v : ℝ) (nz : b ≠ 0) :
    ((a + b*u) - (a + b*v)) / ((a + b) - a) = u - v := by
  rw [show a + b - a = b by ring]
  field_simp
  ring

/-- The transverse component cancels for the three reference preparations.
Here c and s are the cosine and sine of the double angle. -/
theorem reference (c s : ℝ) (unit : c^2 + s^2 = 1) (neg : c < 0) :
    0 < 2*(1-c) ∧ 0 < -2*c ∧
    1 - 2*c*c + (c*c-s*s) = 0 ∧ -2*c*s + 2*c*s = 0 := by
  exact ⟨by linarith, by linarith, by nlinarith, by ring⟩

/-- Local conservation determines the flux from the quiet marginal. -/
theorem accounting (p q a b : ℝ) (same : p+a=q+b) : b=a+p-q := by
  linarith

abbrev Site := Option (Fin 3)

def active (i : Fin 3) (x : Site) : Prop := x = none ∨ x = some i

/-- Read only one end. A previous exit to a different leaf persists. -/
def decode (i : Fin 3) (x : Site) (home : Prop) [Decidable home] : Site :=
  if x = none ∨ x = some i then (if home then none else some i) else x

theorem twoJournals (i : Fin 3) (x y : Site)
    (step : if x = none ∨ x = some i then active i y else y = x) :
    decode i x (y = none) = y ∧ decode i x (y ≠ some i) = y := by
  by_cases h : x = none ∨ x = some i
  · rw [if_pos h] at step
    rcases step with rfl | rfl <;> simp [decode, h]
  · rw [if_neg h] at step
    simp [decode, h, step]

/-- A shared launch delay cancels. Both clock rates and waits may be
unknown. Only one sender's clock enters the comparison. -/
theorem farther (c b d f w v s o e u : ℝ)
    (rate : 0 < c) (wait : 0 ≤ v) (self : 0 ≤ s)
    (first : c*o = 2*d + w + b) (second : c*u = 2*f + v + b)
    (again : c*(e-o) = s+w) (gap : 0 < 2*o-e-u) : f < d := by
  have pos := mul_pos rate gap
  linarith

theorem margin (o e u a : ℝ) (err : a < 1/4)
    (late : 4-a ≤ o) (even : e ≤ 5+a) (early : u ≤ 2+a) :
    0 < 2*o-e-u := by
  linarith

def intensity (a b : ℝ) : ℝ := a^2-a*b+b^2

theorem calibration :
    intensity 0 0 = 0 ∧ intensity 1 0 = 1 ∧
    intensity 0 1 = 1 ∧ intensity (-1) (-1) = 1 := by
  unfold intensity
  constructor
  · ring
  constructor
  · ring
  constructor <;> ring

/-- Identical linear field means at home and for the balanced release.
This holds for any linear receiver, with an arbitrary common offset. -/
theorem blind (a b c : ℝ) :
    ((a+c) + (b+c) + (-a-b+c))/3 = c := by ring

theorem invert (k v w : ℝ) :
    let a := k-w
    let b := v-w
    let h := k+v+w
    let t := (h-a-b)/3
    (t+a=k) ∧ (t+b=v) ∧ (t=w) := by
  dsimp
  constructor
  · ring
  constructor <;> ring

/-- A difference of two mean positions, in squared arm and side units. -/
theorem splitMetric (r s k v w : ℝ) :
    r*(k^2+v^2+w^2) + 2*(r-s/2)*(k*v+k*w+v*w) =
    s/3 * intensity (k-w) (v-w) + (r-s/3)*(k+v+w)^2 := by
  unfold intensity
  ring

assert_no_sorry calibration
assert_no_sorry blind
assert_no_sorry invert
assert_no_sorry splitMetric
assert_no_sorry ratio
assert_no_sorry reference
assert_no_sorry accounting
assert_no_sorry twoJournals
assert_no_sorry farther
assert_no_sorry margin
end ReciprocalSeamV4.Beacon
