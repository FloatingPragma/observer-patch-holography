import Modular
import Ray

/-! Units for the signed cubic pilot. A weight is a coefficient of the
    equilibrium quadrature. Its conversion to a proper-volume density
    and the identification of both clocks are physical hypotheses. -/
namespace V5Common.RayUnits

open OPH.EinsteinBranch OPH.EinsteinBranch.Quantitative
noncomputable section

def volumeWeight (a s w : ℝ) := a^3 * (Real.pi^2/4) * w / s^2

/-- Two complementary exposures. The two active labels share the change. -/
def action (w F : ℝ) :=
  ∑ j, Modular.change (w*F) j * (2*(Real.pi/4)*Modular.active j)

/-- Order three, post-launch response of the centred quadratic mode. -/
def post (s F : ℝ) :=
  16/(3*Real.pi) * ((1/28)/(1-1/28)) * s * F

theorem density {a s w F Δ ρ : ℝ} (ha : 0 < a) (hs : 0 < s) (hw : 0 < w)
    (clock : Δ = 2*Real.pi*a*Modular.step (Real.pi/4))
    (deposit : ρ * volumeWeight a s w * (s*Δ) = action w F) :
    ρ = Real.log 2 / (3*Real.pi^3*a^4) * (6*s*F) := by
  have hl := Real.log_pos (by norm_num : (1:ℝ) < 2)
  have hd : 0 < Δ := by rw [clock]; unfold Modular.step; positivity
  have hv : 0 < volumeWeight a s w := by unfold volumeWeight; positivity
  apply mul_right_cancel₀ (show volumeWeight a s w * (s*Δ) ≠ 0 by positivity)
  rw [← mul_assoc, deposit, action, Modular.price, clock]
  unfold volumeWeight Modular.step
  field_simp
  ring

/-- Local normal comparison. J is the variation of the normal component
    of G + Λg, with fixed Λ. The ruler hypothesis supplies the spatial
    derivative 2(15−3) and the independent correction for finite order. -/
theorem normal {a s w F Δ ρ J G : ℝ} (ha : 0 < a) (hs : 0 < s) (hw : 0 < w)
    (cal : G*Real.log 2 = 2*Real.pi*a^2)
    (clock : Δ = 2*Real.pi*a*Modular.step (Real.pi/4))
    (deposit : ρ * volumeWeight a s w * (s*Δ) = action w F)
    (ruler : a^2*J = 24 * (post s F / (4/27))) :
    J = 8*Real.pi*G*ρ := by
  have hl := Real.log_pos (by norm_num : (1:ℝ) < 2)
  have hg : G = 2*Real.pi*a^2 / Real.log 2 := (eq_div_iff hl.ne').mpr cal
  apply mul_left_cancel₀ (show a^2 ≠ 0 by positivity)
  rw [ruler, hg, density ha hs hw clock deposit]
  unfold post
  field_simp
  ring

/-- Omitting the correction retains exactly 4/27 of the response. -/
theorem attenuation {a s F raw J : ℝ} (ha : 0 < a)
    (observed : a^2*raw = 24 * post s F)
    (corrected : a^2*J = 24 * (post s F / (4/27))) :
    raw = 4/27 * J := by
  apply mul_left_cancel₀ (show a^2 ≠ 0 by positivity)
  rw [observed, mul_left_comm, corrected]
  ring

/-- Ten normals at the common origin, where s = 1 and B = 0.
    K and T are independently calibrated symmetric variations in one frame.
    The hypotheses do not assert coverage at a displaced event. -/
theorem origin {K T : Mat 3} {a Δ G : ℝ} {w : Fin 10 → ℝ} (u : Ray.Signs)
    (hK : ∀ i j, K i j = K j i) (hT : ∀ i j, T i j = T j i)
    (ha : 0 < a) (hw : ∀ r, 0 < w r)
    (cal : G*Real.log 2 = 2*Real.pi*a^2)
    (clock : Δ = 2*Real.pi*a*Modular.step (Real.pi/4))
    (deposit : ∀ r, quadOf T (Window.directions r) * volumeWeight a 1 (w r) *
      (1*Δ) = action (w r) (Ray.readings u r / 6))
    (ruler : ∀ r, a^2*quadOf K (Window.directions r) =
      24 * (post 1 (Ray.readings u r / 6) / (4/27))) (i j : Fin 4) :
    K i j = 8*Real.pi*G*T i j := by
  let B : Mat 3 := fun i j => K i j - (8*Real.pi*G)*T i j
  have sym : ∀ i j, B i j = B j i := by
    intro i j
    unfold B
    rw [hK i j, hT i j]
  have h : ∀ r, |quadOf B (Window.directions r)| ≤ 0 := by
    intro r
    unfold B
    rw [quadOf_sub_smul, normal ha one_pos (hw r) cal clock (deposit r) (ruler r),
      sub_self, abs_zero]
  have b := Window.bound B sym 0 le_rfl h i j
  rw [mul_zero] at b
  exact sub_eq_zero.mp (abs_nonpos_iff.mp b)

assert_no_sorry density
assert_no_sorry normal
assert_no_sorry attenuation
assert_no_sorry origin
#print axioms density
#print axioms normal
#print axioms attenuation
#print axioms origin

end
end V5Common.RayUnits
