import Units

/-! One admitted order-three transition, without summing later visits.
    The source uses the two complementary shutters. Each receiver prices
    one bank per offered report, including absence within the bank. -/
namespace V5Common.RayLocal

open OPH.EinsteinBranch
noncomputable section

/-- F is a signed centred quadratic activation slope. The factor 1/28
    belongs to this mode. The clock-gated exit-four reader is a separate
    measurement from the arrival and its local action. -/
theorem oneHit {s F arrival paid h : ℝ} (mode : arrival = F/28)
    (bank : paid = (Real.pi/4)*arrival)
    (gate : h = (4/(Real.pi/4))*s*paid) :
    h = s*F/7 := by
  rw [gate, bank, mode]
  field_simp
  ring

theorem scale (s F : ℝ) :
    s*F/7 = (3*Real.pi/28)*(RayUnits.post s F / (4/27)) := by
  unfold RayUnits.post
  field_simp
  ring

/-- J is the first variation of the normal component of G + Λg.
    The duration, signed source density and ruler retain the physical
    hypotheses of RayUnits. The bank changes neither the source price
    nor the lapse conversion. -/
theorem normal {a s w F Δ ρ J G arrival paid h : ℝ}
    (ha : 0 < a) (hs : 0 < s) (hw : 0 < w)
    (cal : G*Real.log 2 = 2*Real.pi*a^2)
    (clock : Δ = 2*Real.pi*a*Modular.step (Real.pi/4))
    (source : ρ * RayUnits.volumeWeight a s w * (s*Δ) = RayUnits.action w F)
    (mode : arrival = F/28) (bank : paid = (Real.pi/4)*arrival)
    (gate : h = (4/(Real.pi/4))*s*paid)
    (ruler : a^2*J = 24*h) :
    J = (3*Real.pi/28)*(8*Real.pi*G*ρ) := by
  let ref := 24 * (RayUnits.post s F / (4/27)) / a^2
  have href : a^2 * ref = 24 * (RayUnits.post s F / (4/27)) := by
    unfold ref
    rw [mul_div_cancel₀ _ (show a^2 ≠ 0 by positivity)]
  have unit := RayUnits.normal ha hs hw cal clock source href
  rw [← unit]
  apply mul_left_cancel₀ (show a^2 ≠ 0 by positivity)
  rw [ruler, oneHit mode bank gate, scale, mul_left_comm (a^2), href]
  ring

/-- All components at the single common origin. No displaced or
    timelike continuation follows from the ten normal readings alone. -/
theorem origin {K T : Mat 3} {a Δ G : ℝ} {w arrival paid h : Fin 10 → ℝ}
    (u : Ray.Signs) (hK : ∀ i j, K i j = K j i) (hT : ∀ i j, T i j = T j i)
    (ha : 0 < a) (hw : ∀ r, 0 < w r)
    (cal : G*Real.log 2 = 2*Real.pi*a^2)
    (clock : Δ = 2*Real.pi*a*Modular.step (Real.pi/4))
    (source : ∀ r, quadOf T (Window.directions r) * RayUnits.volumeWeight a 1 (w r) *
      (1*Δ) = RayUnits.action (w r) (Ray.readings u r / 6))
    (mode : ∀ r, arrival r = (Ray.readings u r / 6)/28)
    (bank : ∀ r, paid r = (Real.pi/4)*arrival r)
    (gate : ∀ r, h r = (4/(Real.pi/4))*1*paid r)
    (ruler : ∀ r, a^2*quadOf K (Window.directions r) = 24*h r)
    (i j : Fin 4) :
    K i j = (3*Real.pi/28)*(8*Real.pi*G*T i j) := by
  let B : Mat 3 := fun i j => K i j - ((3*Real.pi/28)*(8*Real.pi*G))*T i j
  have sym : ∀ i j, B i j = B j i := by
    intro i j
    unfold B
    rw [hK i j, hT i j]
  have vanish : ∀ r, |quadOf B (Window.directions r)| ≤ 0 := by
    intro r
    unfold B
    rw [quadOf_sub_smul, normal ha one_pos (hw r) cal clock (source r)
      (mode r) (bank r) (gate r) (ruler r), mul_assoc (3*Real.pi/28) (8*Real.pi*G),
      sub_self, abs_zero]
  have b := Window.bound B sym 0 le_rfl vanish i j
  rw [mul_zero] at b
  rw [← mul_assoc (3*Real.pi/28) (8*Real.pi*G)]
  exact sub_eq_zero.mp (abs_nonpos_iff.mp b)

/-- Rescaling the calibrated aperture coefficient at fixed radius and lapse. -/
theorem aperture (R N : ℝ) :
    (3*Real.pi/28)*(8*R^4*N/(45*Real.pi)) = 2*R^4*N/105 := by
  field_simp
  ring

assert_no_sorry oneHit
assert_no_sorry scale
assert_no_sorry normal
assert_no_sorry origin
assert_no_sorry aperture
#print axioms oneHit
#print axioms scale
#print axioms normal
#print axioms origin
#print axioms aperture

end
end V5Common.RayLocal
