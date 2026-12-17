import Ray

/-! All amplitudes at one event. Geometry and the calibrated screen enter
    as independent leading small-ball coefficients. -/
namespace V5Common.Pole

open OPH.EinsteinBranch
noncomputable section

def normal (x w f b t z : ℝ) : ℝ :=
  x*f/w^4*(t^2+z^2) + 2*(x*b/w^8)*t*z

/-- The initial field and initial normal velocity are specified in physical units. -/
theorem proper (x w t z : ℝ) (hw : 0 < w) :
    normal x w (w^4) (w^8) t z = x*(t+z)^2 := by
  unfold normal
  field_simp
  ring

/-- Within the two uniform multipliers, one rest and one nonorthogonal
    tilt fix the two coefficients once the amplitude is set. -/
theorem unique {x w f b t z : ℝ} (hx : x ≠ 0) (hw : 0 < w)
    (ht : t ≠ 0) (hz : z ≠ 0)
    (rest : normal x w f b 1 0 = x)
    (tilt : normal x w f b t z = x*(t+z)^2) :
    f = w^4 ∧ b = w^8 := by
  have first : x*f/w^4 = x := by simpa [normal] using rest
  have second : x*b/w^8 = x := by
    unfold normal at tilt
    rw [first] at tilt
    apply mul_right_cancel₀ (mul_ne_zero ht hz)
    linarith
  constructor
  · apply mul_left_cancel₀ hx
    exact (div_eq_iff (by positivity : w^4 ≠ 0)).mp first
  · apply mul_left_cancel₀ hx
    exact (div_eq_iff (by positivity : w^8 ≠ 0)).mp second

/-- The uncorrected branch has an exact comparison independent of w. -/
theorem eliminate (x w : ℝ) (hw : 0 < w) :
    (x/w^4)^2 = x*(x/w^8) := by
  field_simp

/-- L is the paired entropy in bits per gain squared. A is the paired
    area in units of 8π a². Both are coefficients of the fourth power
    of the volume radius, after dividing the difference by two. -/
theorem balance (u : Ray.Signs) (x : ℝ) (B : Mat 3)
    (sym : ∀ i j, B i j = B j i)
    (L A : Fin 10 → ℝ)
    (screen : ∀ r, 30*L r = x*Ray.readings u r)
    (area : ∀ r, 30*A r = -quadOf B (Window.directions r))
    (paired : ∀ r, L r + A r = 0) (i j : Fin 4) :
    B i j = x*Ray.tensor u i j := by
  let E : Mat 3 := fun k l => B k l - x*Ray.tensor u k l
  have hs : ∀ k l, E k l = E l k := by
    intro k l
    unfold E
    rw [sym k l, Ray.symmetric u k l]
  have eqs : ∀ r, |quadOf E (Window.directions r)| ≤ 0 := by
    intro r
    unfold E
    rw [quadOf_sub_smul, Ray.test, ← screen r]
    have eq : quadOf B (Window.directions r) - 30*L r = 0 := by
      linarith [area r, paired r]
    rw [eq, abs_zero]
  have small := Window.bound E hs 0 le_rfl eqs i j
  rw [mul_zero] at small
  exact sub_eq_zero.mp (abs_nonpos_iff.mp small)

assert_no_sorry proper
assert_no_sorry unique
assert_no_sorry eliminate
assert_no_sorry balance
#print axioms proper
#print axioms unique
#print axioms eliminate
#print axioms balance

end
end V5Common.Pole
