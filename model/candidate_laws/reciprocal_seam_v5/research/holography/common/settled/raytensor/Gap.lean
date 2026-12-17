import Units
import Screen

/-! The full two-bank action is priced per accepted report at the receiver.
    Its identification with the complete physical source is a hypothesis. -/
namespace V5Common.RayGap

open RayUnits
noncomputable section

theorem normal {a s w q Δ ρ J G h : ℝ} (ha : 0 < a) (hs : 0 < s) (hw : 0 < w)
    (cal : G*Real.log 2 = 2*Real.pi*a^2)
    (clock : Δ = 2*Real.pi*a*Modular.step (Real.pi/4))
    (source : ρ * volumeWeight a s w * (s*Δ) = action w q)
    (gate : h = 4*s*q) (ruler : a^2*J = 24*h) :
    J = 3*Real.pi*(8*Real.pi*G*ρ) := by
  have hl := Real.log_pos (by norm_num : (1:ℝ) < 2)
  have hg : G = 2*Real.pi*a^2 / Real.log 2 := (eq_div_iff hl.ne').mpr cal
  apply mul_left_cancel₀ (show a^2 ≠ 0 by positivity)
  rw [ruler, gate, hg, density ha hs hw clock source]
  field_simp
  ring

theorem distinct {a s q J G ρ h : ℝ} (hs : 0 < s) (hq : q ≠ 0)
    (gate : h = 4*s*q) (ruler : a^2*J = 24*h)
    (ratio : J = 3*Real.pi*(8*Real.pi*G*ρ)) : J ≠ 8*Real.pi*G*ρ := by
  intro eq
  rw [← eq] at ratio
  have nz : J ≠ 0 := by
    intro zero
    rw [zero, mul_zero, gate] at ruler
    exact (mul_ne_zero (by norm_num) (mul_ne_zero (by positivity) hq)) ruler.symm
  exact (show (1:ℝ) < 3*Real.pi by linarith [Real.two_le_pi]).ne
    (mul_right_cancel₀ nz ((one_mul J).trans ratio))

/-- One term of the diamond energy with the unscaled ticket W/s. -/
theorem diamond {a s w q Δ ρ : ℝ} (W : ℝ) (ha : 0 < a) (hs : 0 < s) (hw : 0 < w)
    (clock : Δ = 2*Real.pi*a*Modular.step (Real.pi/4))
    (source : ρ * volumeWeight a s w * (s*Δ) = action w q) :
    2*Real.pi*a*W*ρ*volumeWeight a s w = Real.log 2*(w*(W/s)*q) := by
  rw [density ha hs hw clock source]
  unfold volumeWeight
  field_simp
  ring

/-- The ticket in Screen.fixedVolume multiplies the entire diamond sum.
    Signed terms may cancel even when individual arrivals are nonzero. -/
theorem screen {ι : Type} [Fintype ι] {S : ℝ → ℝ} {a Δ : ℝ}
    {w b W s q ρ : ι → ℝ} (ha : 0 < a) (hs : ∀ i, 0 < s i) (hw : ∀ i, 0 < w i)
    (clock : Δ = 2*Real.pi*a*Modular.step (Real.pi/4))
    (source : ∀ i, ρ i * volumeWeight a (s i) (w i) * (s i*Δ) = action (w i) (q i))
    (reports : HasDerivAt S (Real.log 2 * ∑ i, w i * b i * q i) 0)
    (ticket : ∀ i, b i = 3*Real.pi*W i/s i) :
    HasDerivAt S (3*Real.pi * ∑ i, 2*Real.pi*a*W i*ρ i*volumeWeight a (s i) (w i)) 0 := by
  convert reports using 1
  rw [Finset.mul_sum, Finset.mul_sum]
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [diamond (W i) ha (hs i) (hw i) clock (source i), ticket i]
  ring

assert_no_sorry normal
assert_no_sorry distinct
assert_no_sorry diamond
assert_no_sorry screen
#print axioms normal
#print axioms distinct
#print axioms diamond
#print axioms screen

end
end V5Common.RayGap
