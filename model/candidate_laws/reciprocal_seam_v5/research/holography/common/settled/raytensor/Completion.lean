import Gap

/-! A conditional completion of the angular measurement. The radial and
    mixed metric terms enter only through the supplied normal variation.
    The accepted two-bank source, window and coupling are unchanged. -/
namespace V5Common.RayCompletion

open OPH.EinsteinBranch RayUnits
noncomputable section

theorem normal {a s w q Δ ρ J G h : ℝ} (ha : 0 < a) (hs : 0 < s) (hw : 0 < w)
    (cal : G*Real.log 2 = 2*Real.pi*a^2)
    (clock : Δ = 2*Real.pi*a*Modular.step (Real.pi/4))
    (source : ρ * volumeWeight a s w * (s*Δ) = action w q)
    (gate : h = 4*s*q) (ruler : a^2*J = 24*(1/(3*Real.pi))*h) :
    J = 8*Real.pi*G*ρ := by
  apply mul_left_cancel₀ (show 3*Real.pi ≠ 0 by positivity)
  refine RayGap.normal ha hs hw cal clock source gate ?_
  rw [mul_left_comm, ruler]
  field_simp

/-- A nonzero arrival fixes the required normal multiplier within this
    family. It does not determine individual radial or mixed components. -/
theorem unique {a s w q Δ ρ J G h α : ℝ} (ha : 0 < a) (hs : 0 < s) (hw : 0 < w)
    (cal : G*Real.log 2 = 2*Real.pi*a^2)
    (clock : Δ = 2*Real.pi*a*Modular.step (Real.pi/4))
    (source : ρ * volumeWeight a s w * (s*Δ) = action w q)
    (gate : h = 4*s*q) (ruler : a^2*J = 24*α*h)
    (hq : q ≠ 0) (eq : J = 8*Real.pi*G*ρ) :
    α = 1/(3*Real.pi) := by
  let J₀ := 24*(1/(3*Real.pi))*h / a^2
  have ref : a^2*J₀ = 24*(1/(3*Real.pi))*h :=
    mul_div_cancel₀ _ (show a^2 ≠ 0 by positivity)
  have same := (normal ha hs hw cal clock source gate ref).trans eq.symm
  rw [same, ruler] at ref
  have nz : h ≠ 0 := gate.symm ▸ mul_ne_zero (by positivity) hq
  exact mul_left_cancel₀ (by norm_num : (24:ℝ) ≠ 0) (mul_right_cancel₀ nz ref)

/-- At one common event the ten receiver readings must refer to the same
    two symmetric variations. The OPH window then resolves every entry. -/
theorem origin {K T : Mat 3} {a Δ G : ℝ} {w q h : Fin 10 → ℝ}
    (hK : ∀ i j, K i j = K j i) (hT : ∀ i j, T i j = T j i)
    (ha : 0 < a) (hw : ∀ r, 0 < w r)
    (cal : G*Real.log 2 = 2*Real.pi*a^2)
    (clock : Δ = 2*Real.pi*a*Modular.step (Real.pi/4))
    (source : ∀ r, quadOf T (Window.directions r) * volumeWeight a 1 (w r) *
      (1*Δ) = action (w r) (q r))
    (gate : ∀ r, h r = 4*1*q r)
    (ruler : ∀ r, a^2*quadOf K (Window.directions r) = 24*(1/(3*Real.pi))*h r)
    (i j : Fin 4) : K i j = 8*Real.pi*G*T i j := by
  let B : Mat 3 := fun i j => K i j - (8*Real.pi*G)*T i j
  have sym : ∀ i j, B i j = B j i := by
    intro i j
    unfold B
    rw [hK i j, hT i j]
  have vanish : ∀ r, |quadOf B (Window.directions r)| ≤ 0 := by
    intro r
    unfold B
    rw [quadOf_sub_smul, normal ha one_pos (hw r) cal clock (source r) (gate r)
      (ruler r), sub_self, abs_zero]
  have b := Window.bound B sym 0 le_rfl vanish i j
  rw [mul_zero] at b
  exact sub_eq_zero.mp (abs_nonpos_iff.mp b)

assert_no_sorry normal
assert_no_sorry unique
assert_no_sorry origin
#print axioms normal
#print axioms unique
#print axioms origin

end
end V5Common.RayCompletion
