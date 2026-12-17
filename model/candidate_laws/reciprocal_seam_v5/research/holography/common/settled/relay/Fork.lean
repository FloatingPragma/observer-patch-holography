import ObserverPatchHolography.EinsteinBranch.QuantitativeSmallBall
import ObserverPatchHolography.EinsteinBranch.TileCapacity
import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Util.AssertNoSorry

/-! The full local record at D has three classes AC,B,D.  The response at
the sharp equilibrium is tested against a distinct two-home detector AC.
The last theorem takes proper area and regional kernel identifications as
separate hypotheses, never stationarity or the final gravitational signal. -/

namespace V5Common.Fork

open OPH.EinsteinBranch OPH.EinsteinBranch.Quantitative

noncomputable section

def term (x : ℝ) := -(x * Real.log x)

def regional (x y z : ℝ) := term x + term y + term z

theorem full_slope {u b d : ℝ → ℝ} {x y z : ℝ}
    (hu : HasDerivAt u x 0) (hb : HasDerivAt b y 0) (hd : HasDerivAt d z 0)
    (pu : u 0 = 1/2) (pb : b 0 = 1/4) (pd : d 0 = 1/4) (hn : x+y+z=0) :
    HasDerivAt (fun t => regional (u t) (b t) (d t)) (Real.log 2*(y+z)) 0 := by
  have deriv {w : ℝ → ℝ} {s : ℝ} (hw : HasDerivAt w s 0) (nw : w 0 ≠ 0) :
      HasDerivAt (fun t => term (w t)) (-(s * Real.log (w 0) + w 0 * (s / w 0))) 0 :=
    (hw.mul (hw.log nw)).neg
  have h := ((deriv hu (by rw [pu]; norm_num)).add
    (deriv hb (by rw [pb]; norm_num))).add (deriv hd (by rw [pd]; norm_num))
  convert h using 1
  rw [pu, pb, pd, Real.log_div (by norm_num : (1:ℝ) ≠ 0) (by norm_num : (2:ℝ) ≠ 0),
    Real.log_div (by norm_num : (1:ℝ) ≠ 0) (by norm_num : (4:ℝ) ≠ 0), Real.log_one]
  have h4 : Real.log 4 = 2 * Real.log 2 := by
    rw [show (4:ℝ) = 2*2 by norm_num, Real.log_mul (by norm_num) (by norm_num), two_mul]
  rw [h4, show x = -(y+z) by linarith]
  ring

/-- OPH's uniform-word lemma on the *full* local register for either resolved letter. -/
theorem count_balance :
    Real.log (2/4) - Real.log (1/4) + (Real.log 1 - Real.log 2) = 0 :=
  TileCapacity.uniform_word_transfer 2 1 4 (by norm_num) (by norm_num) (by norm_num)

/-- r and l are changes in the load-flip probabilities in one visit.
    k is the initial mean of the isolated interior exchange generator. -/
theorem branch {a b c d r l k : ℝ} (hn : a+b+c+d = 0)
    (inside : r = (b+d)/2) (outside : l = (a+c)/2)
    (gen : k = Real.pi/4*(b+d)) :
    r + l = 0 ∧ Real.log 2*(b+d) + 2*Real.log 2*l = 0 ∧
    Real.log 2*(b+d) = 4*Real.log 2/Real.pi*k := by
  refine ⟨by linarith, ?_, ?_⟩
  · rw [show b+d = -2*l by linarith]
    ring
  · rw [gen]
    have hπ := Real.pi_pos
    field_simp

/-- Three ordinary fixed-volume contrasts are necessary and sufficient on
    this four-outcome register for every normalized first variation. -/
theorem three_comparisons (A B C D gain : ℝ) (hg : 0 < gain) :
    (∀ a b c d : ℝ, a+b+c+d = 0 →
      Real.log 2*(b+d)+gain*(A*a+B*b+C*c+D*d) = 0) ↔
    A = C ∧ B = D ∧ gain*(A-B) = Real.log 2 := by
  constructor
  · intro h
    have hac := h 1 0 (-1) 0 (by norm_num)
    have hbd := h 0 1 0 (-1) (by norm_num)
    have hba := h (-1) 1 0 0 (by norm_num)
    refine ⟨mul_left_cancel₀ hg.ne' ?_, mul_left_cancel₀ hg.ne' ?_, ?_⟩ <;> linarith
  · rintro ⟨rfl,rfl,h⟩ a b c d hn
    rw [← h, show a = -(b+c+d) by linarith]
    ring

/-- Reuse the ten-frame Einstein implication. The calibration scale is
    area per unit change of the *outside* one-contact flip probability.
    eb and ea are the two geometric expansion errors, es the mismatch of
    bulk entropy with the D register, em the error of the proper area reader. -/
theorem from_exterior (G T : Mat 3)
    (hG : ∀ i j, G i j = G j i) (hT : ∀ i j, T i j = T j i)
    (s a x l : Fin 10 → ℝ) (Λ gain scale ℓ eb ea es em : ℝ)
    (hg : 0 < gain) (hℓ : 0 < ℓ) (heb : 0 ≤ eb) (hea : 0 ≤ ea)
    (hes : 0 ≤ es) (hem : 0 ≤ em)
    (cal : gain*scale = 2 * Real.log 2)
    (mass : ∀ r, x r + 2*l r = 0)
    (regional_read : ∀ r, |s r-Real.log 2*x r| ≤ es)
    (metric : ∀ r, |a r-scale*l r| ≤ em)
    (bulk : ∀ r, |s r-2*Real.pi*coefficient ℓ*quadOf T (probes r)| ≤ eb)
    (curvature : ∀ r, |a r+coefficient ℓ*(quadOf G (probes r)-Λ)| ≤ ea)
    (i j : Fin 4) :
    |residual G T Λ gain i j| ≤
      17/8*((eb+gain*ea+(es+gain*em))/(gain*coefficient ℓ)) := by
  refine small_ball_tensor_bound G T hG hT s a Λ gain ℓ eb ea (es+gain*em)
    hg hℓ heb hea (by positivity) bulk curvature ?_ i j
  intro r
  have eq : s r+gain*a r = (s r-Real.log 2*x r) + gain*(a r-scale*l r) := by
    rw [show x r = -2*l r by linarith [mass r], mul_sub gain, ← mul_assoc gain scale, cal]
    ring
  rw [eq]
  refine (abs_add_le _ _).trans (add_le_add (regional_read r) ?_)
  rw [abs_mul, abs_of_pos hg]
  exact mul_le_mul_of_nonneg_left (metric r) hg.le

assert_no_sorry full_slope
assert_no_sorry count_balance
assert_no_sorry branch
assert_no_sorry three_comparisons
assert_no_sorry from_exterior
#print axioms from_exterior
end
end V5Common.Fork
