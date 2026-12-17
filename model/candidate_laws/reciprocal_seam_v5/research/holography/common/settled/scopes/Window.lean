import ObserverPatchHolography.EinsteinBranch.QuantitativeSmallBall
import Tangent

/-! A complete set of probes inside one static observation window.
    The measured patch is open. A light ray on its boundary is excluded.
    All coordinates and quadratics use the upstream OPH conventions. -/
namespace V5Common.Window

open OPH.EinsteinBranch OPH.EinsteinBranch.Quantitative
open V5Common.Sky.Tangent

noncomputable section

def directions : Fin 10 → V 3 :=
  ![![1,0,0,0], ![5/4,3/4,0,0], ![5/4,-3/4,0,0],
    ![5/4,0,3/4,0], ![5/4,0,-3/4,0], ![5/4,0,0,3/4], ![5/4,0,0,-3/4],
    ![9/7,4/7,4/7,0], ![9/7,4/7,0,4/7], ![9/7,0,4/7,4/7]]

theorem usable (r : Fin 10) :
    quadOf (eta 3) (directions r) = -1 ∧ 0 < directions r 0 ∧
    (3/4)*directions r 0 ≤ 27/28 := by
  fin_cases r <;>
    norm_num [directions, quadOf, bilinOf, eta, Fin.sum_univ_succ]

theorem old_window (r : Fin 10) : (3/4)*probes r 0 < 1 ↔ r = 0 := by
  fin_cases r <;> norm_num [probes]

/-- Universal lower bound. Any number of unit directions inside the
    window can see a residual of size 25/7 as at most one. -/
def hidden : Mat 3 := fun i j => if i = j then (if i = 0 then -1 else 25/7) else 0

theorem hidden_size : hidden 1 1 = 25/7 ∧ (∀ i j, hidden i j = hidden j i) := by
  constructor
  · norm_num [hidden]
  intro i j
  by_cases h : i = j
  · rw [h]
  simp [hidden, h, Ne.symm h]

theorem hidden_reading (u : V 3) (unit : quadOf (eta 3) u = -1)
    (future : 0 < u 0) (fit : (3/4)*u 0 < 1) : |quadOf hidden u| ≤ 1 := by
  have margin : u 0 < 4/3 := by linarith
  have sq : u 0 * u 0 < (4/3:ℝ)*(4/3) :=
    mul_self_lt_mul_self future.le margin
  simp [quadOf, bilinOf, eta, hidden, Fin.sum_univ_succ] at unit ⊢
  apply abs_le.mpr
  constructor
  · nlinarith [sq_nonneg (u 1), sq_nonneg (u 2), sq_nonneg (u 3)]
  · nlinarith

def forward (x : Coords) : Coords :=
  ![x 0,
    25/16*x 0 + 15/8*x 1 + 9/16*x 4, 25/16*x 0 - 15/8*x 1 + 9/16*x 4,
    25/16*x 0 + 15/8*x 2 + 9/16*x 7, 25/16*x 0 - 15/8*x 2 + 9/16*x 7,
    25/16*x 0 + 15/8*x 3 + 9/16*x 9, 25/16*x 0 - 15/8*x 3 + 9/16*x 9,
    (81*x 0+72*(x 1+x 2)+16*(x 4+2*x 5+x 7))/49,
    (81*x 0+72*(x 1+x 3)+16*(x 4+2*x 6+x 9))/49,
    (81*x 0+72*(x 2+x 3)+16*(x 7+2*x 8+x 9))/49]

def recover (q : Coords) : Coords :=
  ![q 0,
    4/15*(q 1-q 2), 4/15*(q 3-q 4), 4/15*(q 5-q 6),
    8/9*(q 1+q 2)-25/9*q 0,
    49/32*q 7+71/288*q 0-47/45*(q 1+q 3)+7/45*(q 2+q 4),
    49/32*q 8+71/288*q 0-47/45*(q 1+q 5)+7/45*(q 2+q 6),
    8/9*(q 3+q 4)-25/9*q 0,
    49/32*q 9+71/288*q 0-47/45*(q 3+q 5)+7/45*(q 4+q 6),
    8/9*(q 5+q 6)-25/9*q 0]

theorem identity (x : Coords) : recover (forward x) = x := by
  funext i
  fin_cases i <;> simp [recover, forward] <;> ring

theorem tomography (x : Coords) (r : Fin 10) :
    forward x r = quadOf (matrix x) (directions r) := by
  fin_cases r <;>
    simp [forward, directions, matrix, quadOf, bilinOf, Fin.sum_univ_succ] <;> ring

theorem stability (q : Coords) (ε : ℝ) (hε : 0 ≤ ε)
    (hq : ∀ i, |q i| ≤ ε) (i : Fin 10) : |recover q i| ≤ 41/9*ε := by
  have b0 := abs_le.mp (hq 0)
  have b1 := abs_le.mp (hq 1)
  have b2 := abs_le.mp (hq 2)
  have b3 := abs_le.mp (hq 3)
  have b4 := abs_le.mp (hq 4)
  have b5 := abs_le.mp (hq 5)
  have b6 := abs_le.mp (hq 6)
  have b7 := abs_le.mp (hq 7)
  have b8 := abs_le.mp (hq 8)
  have b9 := abs_le.mp (hq 9)
  apply abs_le.mpr
  fin_cases i <;> simp [recover] <;> constructor <;> linarith

theorem sharp : (∀ r, |sharpCharges r| ≤ 1) ∧ recover sharpCharges 4 = 41/9 := by
  refine ⟨decoder_bound_sharp.1, ?_⟩
  change (8/9:ℝ)*(1+1)-25/9*(-1) = 41/9
  norm_num

theorem bound (B : Mat 3) (sym : ∀ i j, B i j = B j i) (ε : ℝ) (he : 0 ≤ ε)
    (h : ∀ i, |quadOf B (directions i)| ≤ ε) (i j : Fin 4) :
    |B i j| ≤ 41/9*ε := by
  let x := coordinates B
  have hx : matrix x = B := matrix_coordinates B sym
  have tested : ∀ r, |forward x r| ≤ ε := by
    intro r
    rw [tomography, hx]
    exact h r
  have result : ∀ r, |x r| ≤ 41/9*ε := by
    intro r
    simpa only [identity] using stability (forward x) ε he tested r
  rw [← hx]
  fin_cases i <;> fin_cases j <;> simp [matrix] <;> apply result

theorem reading (G T : Mat 3) (Λ η : ℝ) (r : Fin 10) :
    quadOf (residual G T Λ η) (directions r) =
      quadOf G (directions r)-Λ-(2*Real.pi/η)*quadOf T (directions r) := by
  have he : (fun i j => G i j+Λ*OPH.EinsteinBranch.eta 3 i j) =
      fun i j => G i j-(-Λ)*OPH.EinsteinBranch.eta 3 i j := by
    funext i j
    ring
  unfold OPH.EinsteinBranch.Quantitative.residual
  rw [quadOf_sub_smul, he, quadOf_sub_smul, (usable r).1]
  ring

/-- The measured action is the signed difference of the middle-line
    responses to the parallel and opposite inputs on matched exposures.
    Read at the same incidence as the angular survey and public register. -/
theorem signed {q x y z W : ℝ → ℝ} {k s w : ℝ}
    (hq : DifferentiableAt ℝ q 0) (hx : DifferentiableAt ℝ x 0)
    (hy : DifferentiableAt ℝ y 0) (hz : DifferentiableAt ℝ z 0)
    (q₀ : q 0 = 1/2) (x₀ : x 0 = 0) (y₀ : y 0 = 0) (z₀ : z 0 = 3/4)
    (hk : k ≠ 0)
    (protocol : ∀ t, W t = -k*(q t*((x t)^2+(y t)^2+(z t)^2)))
    (action : HasDerivAt W w 0)
    (reports : HasDerivAt (fun t => bulkEntropy (data dim (prob (q t) (z t)))) s 0) :
    s = Real.log 2/k*w := by
  have rate := area_rate hq hx hy hz q₀ x₀ y₀ z₀
  have hs := reports.sub (action.const_mul (Real.log 2/k))
  have eq : s - Real.log 2/k*w = 0 := by
    apply hs.unique
    convert rate using 1
    funext t
    simp only [Pi.sub_apply, protocol]
    field_simp
    ring
  exact sub_eq_zero.mp eq

/-- Ten windows that fit. Stress enters through the independently
scored action. Geometry enters through the angular survey of that
same region. Both physical errors remain inputs. -/
theorem withinWindow {K T : Mat 3} {L η Λ ℓ eb ea k : ℝ}
    {q x y z W : Fin 10 → ℝ → ℝ} {s a w : Fin 10 → ℝ}
    (hK : ∀ i j, K i j = K j i) (hT : ∀ i j, T i j = T j i)
    (hη : 0 < η) (hℓ : 0 < ℓ) (heb : 0 ≤ eb) (hea : 0 ≤ ea)
    (cal : η*(4*Real.pi*L^2) = Real.log 2)
    (hq : ∀ i, DifferentiableAt ℝ (q i) 0) (hx : ∀ i, DifferentiableAt ℝ (x i) 0)
    (hy : ∀ i, DifferentiableAt ℝ (y i) 0) (hz : ∀ i, DifferentiableAt ℝ (z i) 0)
    (q₀ : ∀ i, q i 0 = 1/2) (x₀ : ∀ i, x i 0 = 0)
    (y₀ : ∀ i, y i 0 = 0) (z₀ : ∀ i, z i 0 = 3/4)
    (reports : ∀ i, HasDerivAt (fun t =>
      bulkEntropy (data dim (prob (q i t) (z i t)))) (s i) 0)
    (angular : ∀ i, HasDerivAt (fun t =>
      4*Real.pi*L^2*(q i t*((x i t)^2+(y i t)^2+(z i t)^2))) (a i) 0)
    (hk : k ≠ 0)
    (protocol : ∀ i t, W i t = -k*(q i t*((x i t)^2+(y i t)^2+(z i t)^2)))
    (action : ∀ i, HasDerivAt (W i) (w i) 0)
    (source : ∀ i, |Real.log 2/k*w i - 2*Real.pi*coefficient ℓ*quadOf T (directions i)| ≤ eb)
    (survey : ∀ i, |a i + coefficient ℓ*(quadOf K (directions i)-Λ)| ≤ ea)
    (i j : Fin 4) :
    |OPH.EinsteinBranch.Quantitative.residual K T Λ η i j| ≤
      41/9*((eb+η*ea)/(η*coefficient ℓ)) := by
  apply bound
  · intro u v
    simp only [OPH.EinsteinBranch.Quantitative.residual, hK u v, hT u v, eta_symm u v]
  · have := coefficient_pos ℓ hℓ
    positivity
  · intro b
    have rate := area_rate (hq b) (hx b) (hy b) (hz b)
      (q₀ b) (x₀ b) (y₀ b) (z₀ b)
    have hs := (reports b).add ((angular b).const_mul η)
    have eq : s b + η*a b = 0 := by
      apply hs.unique
      convert rate using 1
      funext t
      simp only [Pi.add_apply, ← cal]
      ring
    have link := signed (hq b) (hx b) (hy b) (hz b)
      (q₀ b) (x₀ b) (y₀ b) (z₀ b) hk (protocol b) (action b) (reports b)
    rw [reading]
    have h : |s b - 2*Real.pi*coefficient ℓ*quadOf T (directions b)| ≤ eb := by
      rw [link]; exact source b
    simpa only [add_zero] using residual_bound (s b) (a b)
      (quadOf K (directions b)) (quadOf T (directions b))
      Λ η ℓ eb ea 0 hη hℓ h (survey b) (by rw [eq, abs_zero])

assert_no_sorry old_window
assert_no_sorry usable
assert_no_sorry hidden_reading
assert_no_sorry hidden_size
assert_no_sorry sharp
assert_no_sorry signed
assert_no_sorry withinWindow
#print axioms signed
#print axioms withinWindow

end
end V5Common.Window
