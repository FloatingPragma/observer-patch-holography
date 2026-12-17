import Completion

/-! Coincident marks on independent renewal banks. The geometric meaning
    of the statistical ruler and the two-bank source remain hypotheses. -/

namespace V5Common.Agreement

open OPH.EinsteinBranch RayUnits
noncomputable section

def paired (p : ℝ) : ℝ := p^2 / (p^2 + (1-p)^2)

theorem shift (v : ℝ) :
    paired (1/2 + v) - 1/2 = 2*v/(1+4*v^2) := by
  have hp : 0 < 1+4*v^2 := by positivity
  have hd : 0 < (1/2+v)^2 + (1-(1/2+v))^2 := by nlinarith
  unfold paired
  apply (eq_div_iff hp.ne').mpr
  have eq := div_mul_cancel₀ ((1/2+v)^2) hd.ne'
  linear_combination 2 * eq

/-- One shared gate for both polar signs reproduces the square
    of the angular scale, independent gates do not. -/
theorem square (Q s rate : ℝ) (rule : rate^2 = Q*s^2/2) :
    (2*rate)^2 = 2*Q*s^2 := by
  nlinarith

theorem twoGates (Q s : ℝ) (hQ : 0 < Q) (hs : 0 < s)
    (agree : 4*Q^2*s^2 = 2*Q*s^2) : Q = 1/2 := by
  have hz : Q*s^2 ≠ 0 := by positivity
  have eq : (4*Q-2)*(Q*s^2) = 0 := by linarith
  linarith [(mul_eq_zero.mp eq).resolve_right hz]

theorem calibration {b l s : ℝ}
    (dwell : b * (Real.sqrt 2 * (3*Real.pi/4)) = 1)
    (localRate : l = s/Real.sqrt 2) :
    2*b*l = 4*s/(3*Real.pi) := by
  have hsq : (Real.sqrt 2)^2 = 2 := Real.sq_sqrt (by norm_num)
  have hz : Real.sqrt 2 ≠ 0 := by positivity
  have bp : b * Real.sqrt 2 * (3*Real.pi) = 4 := by linarith
  have hb : b * (3*Real.pi) = 2*Real.sqrt 2 := by
    calc
      _ = b * (3*Real.pi) * ((Real.sqrt 2)^2/2) := by rw [hsq]; ring
      _ = b * Real.sqrt 2 * (3*Real.pi) * Real.sqrt 2 / 2 := by ring
      _ = _ := by rw [bp]; ring
  rw [localRate]
  apply (eq_div_iff (by positivity : 3*Real.pi ≠ 0)).mpr
  calc
    _ = 2 * (b * (3*Real.pi)) * (s / Real.sqrt 2) := by ring
    _ = _ := by rw [hb]; field_simp; ring

/-- Volume and rim variations divided by 4πa³ and 8πa², respectively.
    The two readings come from separate banks. -/
theorem stationary {S : ℝ → ℝ} {b l R c q h V A : ℝ}
    (hR : 0 < R)
    (dwell : b * (Real.sqrt 2 * (3*Real.pi/4)) = 1)
    (localRate : l = 1/Real.sqrt 2)
    (gate : h = 2*b*l*q)
    (inside : V = (R^3-6*R^5/5)*h)
    (rim : A = R^2*c*(1-2*R^2)*h)
    (journal : HasDerivAt S (Real.log 2 * (16/(15*Real.pi)*R^4*c*q)) 0) :
    HasDerivAt S (Real.log 2 * (c/R*V - A)) 0 := by
  have eq : c/R*V - A = 16/(15*Real.pi)*R^4*c*q := by
    rw [inside, rim, gate, calibration dwell localRate]
    field_simp
    ring
  rw [eq]
  exact journal

/-- Dwell times weighted by the pair disagreement probability
    reproduce the distribution of the terminal hits. -/
theorem occupation {b s l d t : ℝ} (hd : d = s^2/2)
    (ht : t*l = 1) (hit : l^2 = d) :
    b*t*(s^2/2) = b*l := by
  rw [← hd, ← hit, pow_two]
  linear_combination b*l*ht

theorem origin {K T : Mat 3} {a Δ G b l : ℝ}
    {w q h lap : Fin 10 → ℝ}
    (hK : ∀ i j, K i j = K j i) (hT : ∀ i j, T i j = T j i)
    (ha : 0 < a) (hw : ∀ r, 0 < w r)
    (cal : G*Real.log 2 = 2*Real.pi*a^2)
    (clock : Δ = 2*Real.pi*a*Modular.step (Real.pi/4))
    (source : ∀ r, quadOf T (Window.directions r) * volumeWeight a 1 (w r) *
      (1*Δ) = action (w r) (q r))
    (dwell : b * (Real.sqrt 2 * (3*Real.pi/4)) = 1)
    (localRate : l = 1/Real.sqrt 2)
    (gate : ∀ r, h r = 2*b*l*q r)
    (cubic : ∀ r, lap r = -15*h r)
    (gauss : ∀ r, a^2*quadOf K (Window.directions r) = -2*(lap r+3*h r))
    (i j : Fin 4) : K i j = 8*Real.pi*G*T i j := by
  apply RayCompletion.origin (h := fun r => 4*1*q r) hK hT ha hw cal clock source
    (fun r => rfl) _ i j
  intro r
  rw [gauss, cubic, gate, calibration dwell localRate]
  ring

/-- Central reference. F is the signed drive times the squared projected
    polarization. D is the trace of the spatial Hessian of the opening.
    The normal Gauss identity includes a vanishing extrinsic term. -/
theorem relative {K T : Mat 3} {a Δ G b l : ℝ}
    {w q D F : Fin 10 → ℝ}
    (hK : ∀ i j, K i j = K j i) (hT : ∀ i j, T i j = T j i)
    (ha : 0 < a) (hw : ∀ r, 0 < w r)
    (cal : G*Real.log 2 = 2*Real.pi*a^2)
    (clock : Δ = 2*Real.pi*a*Modular.step (Real.pi/4))
    (source : ∀ r, quadOf T (Window.directions r) * volumeWeight a 1 (w r) *
      (1*Δ) = action (w r) (q r))
    (dwell : b * (Real.sqrt 2 * (3*Real.pi/4)) = 1)
    (localRate : l = 1/Real.sqrt 2)
    (arrival : ∀ r, q r = F r/168)
    (hessian : ∀ r, D r = -(2*b*l)*F r/14)
    (gauss : ∀ r, a^2*quadOf K (Window.directions r) = -2*D r)
    (i j : Fin 4) : K i j = 8*Real.pi*G*T i j := by
  apply RayCompletion.origin (h := fun r => 4*1*q r) hK hT ha hw cal clock source
    (fun r => rfl) _ i j
  intro r
  change _ = 24 * (1 / (3 * Real.pi)) * (4 * 1 * q r)
  rw [gauss, hessian, arrival r, calibration dwell localRate]
  ring

assert_no_sorry relative
#print axioms relative
assert_no_sorry shift
assert_no_sorry square
assert_no_sorry twoGates
assert_no_sorry calibration
assert_no_sorry stationary
assert_no_sorry occupation
assert_no_sorry origin
#print axioms shift
#print axioms square
#print axioms twoGates
#print axioms calibration
#print axioms stationary
#print axioms occupation
#print axioms origin
end
end V5Common.Agreement
