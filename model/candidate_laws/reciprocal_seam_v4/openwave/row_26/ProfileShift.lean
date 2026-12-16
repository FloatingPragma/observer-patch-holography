import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Moving a common enclosing aperture from holder 2 to holder 3.
The flat-ball kernel, site profile, common units and distances are inputs.
Here t = (radius/pitch)^2 and D = (distance 25/pitch)^2. -/

namespace ReciprocalSeam.ProfileShift

structure Profile (t D a F₃ F₂ R₃ R₂ : ℝ) : Prop where
  gain : 0 < a
  f3 : F₃ = a*(2*t-1)
  f2 : F₂ = a*(2*t-4)
  r3 : R₃ = a*(4*t-5)/2
  r2 : R₂ = a*(4*t-4-D)/2

variable {t D a F₃ F₂ R₃ R₂ : ℝ}

theorem shifts (h : Profile t D a F₃ F₂ R₃ R₂) :
    F₃-F₂ = 3*a ∧ R₃-R₂ = a*(D-1)/2 := by
  rw [h.f3, h.f2, h.r3, h.r2]
  constructor <;> ring

theorem denominator (h : Profile t D a F₃ F₂ R₃ R₂) : 0 < F₃-F₂ := by
  linarith [(shifts h).1, h.gain]

theorem ratio (h : Profile t D a F₃ F₂ R₃ R₂) :
    (R₃-R₂)/(F₃-F₂) = (D-1)/6 := by
  apply (div_eq_iff (denominator h).ne').mpr
  rw [(shifts h).1, (shifts h).2]
  ring

theorem layouts (h : Profile t D a F₃ F₂ R₃ R₂) :
    (D = 4 → (R₃-R₂)/(F₃-F₂) = 1/2) ∧
    (D = 7 → (R₃-R₂)/(F₃-F₂) = 1) := by
  rw [ratio h]
  constructor <;> intro hd <;> linarith

/-- X and Y are the reported shifts on F and R. Each is a difference
of two readings, each accurate to ε in the same units. -/
theorem errors {f₃ f₂ r₃ r₂ ε : ℝ}
    (hf₃ : |f₃-F₃| ≤ ε) (hf₂ : |f₂-F₂| ≤ ε)
    (hr₃ : |r₃-R₃| ≤ ε) (hr₂ : |r₂-R₂| ≤ ε) :
    |(f₃-f₂)-(F₃-F₂)| ≤ 2*ε ∧ |(r₃-r₂)-(R₃-R₂)| ≤ 2*ε := by
  rw [abs_le] at hf₃ hf₂ hr₃ hr₂
  constructor <;> rw [abs_le] <;> constructor <;> linarith

variable {X Y ε : ℝ}

theorem classify (h : Profile t D a F₃ F₂ R₃ R₂)
    (hx : |X-(F₃-F₂)| ≤ 2*ε) (hy : |Y-(R₃-R₂)| ≤ 2*ε)
    (budget : 14*ε < 3*a) :
    0 < X ∧ (D = 4 → 4*Y < 3*X) ∧ (D = 7 → 3*X < 4*Y) := by
  rw [(shifts h).1, abs_le] at hx
  rw [(shifts h).2, abs_le] at hy
  refine ⟨by linarith, ?_, ?_⟩ <;> intro hd <;> rw [hd] at hy <;> linarith

/-- An alternative resolution check using only X and ε. It does not
require a lower calibration bound on the unobserved gain a. -/
theorem bands (h : Profile t D a F₃ F₂ R₃ R₂)
    (hx : |X-(F₃-F₂)| ≤ 2*ε) (hy : |Y-(R₃-R₂)| ≤ 2*ε) :
    (D = 4 → |2*Y-X| ≤ 6*ε) ∧ (D = 7 → |Y-X| ≤ 4*ε) := by
  rw [(shifts h).1, abs_le] at hx
  rw [(shifts h).2, abs_le] at hy
  constructor <;> intro hd <;> rw [hd] at hy <;> rw [abs_le] <;> constructor <;> linarith

theorem disjoint (resolved : 14*ε < X)
    (four : |2*Y-X| ≤ 6*ε) (seven : |Y-X| ≤ 4*ε) : False := by
  rw [abs_le] at four seven
  linarith

/-- Any fixed nonnegative site weights, even without enclosure.
The inner and outer sums include the same positive conversion. -/
theorem weights {inner outer F R : ℝ} (hi : 0 ≤ inner) (ho : 0 ≤ outer)
    (hf : F = inner) (hr : R = (inner+outer)/2) : 0 ≤ F ∧ F ≤ 2*R := by
  constructor <;> linarith

/-- Compare both inward shifts, 2 to 3 and 5 to 4. -/
noncomputable def both (f₃ f₂ r₃ r₂ f₄ f₅ r₄ r₅ : ℝ) : ℝ :=
  ((f₃-f₂)-(r₃-r₂)) + ((f₄-f₅)-(r₄-r₅))

variable {V : Type*} [AddCommGroup V]
variable {F₄ F₅ R₄ R₅ : ℝ}

/-- Any common positive definite form on the contact plane gives a real
inner product g. Use Q as its squared norm throughout. x,y,z are the directed steps
23,34,45. The squared radius t must enclose the profile at all centres. -/
theorem two_sided (Q : V → ℝ) (g : V → V → ℝ) (x y z : V)
    (add : ∀ u v, Q (u+v) = Q u + Q v + 2*g u v)
    (sub : ∀ u v, Q (u-v) = Q u + Q v - 2*g u v)
    (lin : ∀ u v w, g (u+v) w = g u w + g v w)
    (f₃ : F₃ = a*(2*t-Q y))
    (f₂ : F₂ = a*(2*t-Q x-Q (x+y)))
    (r₃ : R₃ = a*(4*t-Q x-Q y-Q (y+z))/2)
    (r₂ : R₂ = a*(4*t-Q x-Q (x+y)-Q (x+y+z))/2)
    (f₄ : F₄ = a*(2*t-Q y))
    (f₅ : F₅ = a*(2*t-Q z-Q (y+z)))
    (r₄ : R₄ = a*(4*t-Q z-Q y-Q (x+y))/2)
    (r₅ : R₅ = a*(4*t-Q z-Q (y+z)-Q (x+y+z))/2) :
    both F₃ F₂ R₃ R₂ F₄ F₅ R₄ R₅ = a*Q (x-z) := by
  rw [both, f₃, f₂, r₃, r₂, f₄, f₅, r₄, r₅]
  simp only [add, sub, lin]
  ring

theorem sign (Q : V → ℝ) (x z : V) (ha : 0 < a)
    (zero : Q 0 = 0) (pd : ∀ u, u ≠ 0 → 0 < Q u) :
    (x = z → a*Q (x-z) = 0) ∧ (x ≠ z → 0 < a*Q (x-z)) := by
  constructor
  · intro hx
    simp [hx, zero]
  · intro hx
    exact mul_pos ha (pd _ (sub_ne_zero.mpr hx))

theorem two_sided_error {f₃ f₂ r₃ r₂ f₄ f₅ r₄ r₅ : ℝ}
    (hf₃ : |f₃-F₃| ≤ ε) (hf₂ : |f₂-F₂| ≤ ε)
    (hr₃ : |r₃-R₃| ≤ ε) (hr₂ : |r₂-R₂| ≤ ε)
    (hf₄ : |f₄-F₄| ≤ ε) (hf₅ : |f₅-F₅| ≤ ε)
    (hr₄ : |r₄-R₄| ≤ ε) (hr₅ : |r₅-R₅| ≤ ε) :
    |both f₃ f₂ r₃ r₂ f₄ f₅ r₄ r₅ - both F₃ F₂ R₃ R₂ F₄ F₅ R₄ R₅| ≤ 8*ε := by
  obtain ⟨u,v⟩ := errors hf₃ hf₂ hr₃ hr₂
  obtain ⟨w,z⟩ := errors hf₄ hf₅ hr₄ hr₅
  unfold both
  rw [abs_le] at u v w z ⊢
  constructor <;> linarith only [u,v,w,z]

assert_no_sorry shifts
assert_no_sorry denominator
assert_no_sorry ratio
assert_no_sorry layouts
assert_no_sorry errors
assert_no_sorry classify
assert_no_sorry bands
assert_no_sorry disjoint
assert_no_sorry weights
assert_no_sorry two_sided
assert_no_sorry sign
assert_no_sorry two_sided_error

end ReciprocalSeam.ProfileShift
