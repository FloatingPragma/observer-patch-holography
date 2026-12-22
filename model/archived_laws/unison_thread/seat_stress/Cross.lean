import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-!
The first bit distinguishes two backgrounds at edge 408 on write 1.
The second distinguishes stay and move at 105–107 on write 3.
The comparison assumes matched readings. All compensations in the
tested class are sums of terms depending on either bit separately.
An exchange depending jointly on both bits lies outside this test.
-/

namespace Thread.Cross
noncomputable section

abbrev Panel := Bool → Bool → ℝ

def contrast (H : Panel) :=
  (H true true - H true false) - (H false true - H false false)

def residual (H : Panel) (u v : Bool → ℝ) : Panel := fun b j => H b j + u b + v j

theorem invariant (H : Panel) (u v : Bool → ℝ) :
    contrast (residual H u v) = contrast H := by
  unfold contrast residual
  ring

theorem necessary (H : Panel) (u v : Bool → ℝ)
    (closed : ∀ b j, residual H u v b j = 0) : contrast H = 0 := by
  rw [← invariant H u v]
  simp [contrast, closed]

private theorem four (H : Panel) (ε : ℝ) (h : ∀ b j, |H b j| ≤ ε) :
    |contrast H| ≤ 4 * ε := by
  have bounds := fun b j => abs_le.mp (h b j)
  unfold contrast
  apply abs_le.mpr
  constructor <;> linarith [bounds false false, bounds false true,
    bounds true false, bounds true true]

theorem propagation (reported H : Panel) (ε : ℝ)
    (h : ∀ b j, |reported b j - H b j| ≤ ε) :
    |contrast reported - contrast H| ≤ 4 * ε := by
  have e := four (fun b j => reported b j - H b j) ε h
  convert e using 2
  unfold contrast
  ring

def peak (H : Panel) :=
  max (max |H false false| |H false true|) (max |H true false| |H true true|)

theorem lower (H : Panel) (u v : Bool → ℝ) :
    |contrast H| / 4 ≤ peak (residual H u v) := by
  let R := residual H u v
  have h : ∀ b j, |R b j| ≤ peak R := by
    intro b j
    cases b <;> cases j <;> simp [peak]
  rw [← invariant H u v]
  exact (div_le_iff₀ (by norm_num : (0 : ℝ) < 4)).mpr
    (by rw [mul_comm]; exact four R _ h)

theorem robust (reported H : Panel) (u v : Bool → ℝ) (ε : ℝ)
    (h : ∀ b j, |reported b j - H b j| ≤ ε) :
    |contrast reported| / 4 - ε ≤ peak (residual H u v) := by
  have a := abs_add_le (contrast reported - contrast H) (contrast H)
  rw [sub_add_cancel] at a
  linarith [propagation reported H ε h, lower H u v]

/-- A,B,C are fixed conditional means on equal, stay and exchange.
Only the mixture weights vary with the equal-input fraction f. -/
def mean (A B C f : ℝ) := f * A + (1-f) * ((B+C)/2)
def slope (A B C : ℝ) := A - (B+C)/2

theorem meanSlope (A B C f : ℝ) : HasDerivAt (mean A B C) (slope A B C) f := by
  have x := hasDerivAt_id' (𝕜 := ℝ) f
  convert (x.mul_const A).add ((x.const_sub 1).mul_const ((B+C)/2)) using 1
  unfold slope
  ring

/-- The entropy here is that of the six words alone. -/
def entropy (f : ℝ) :=
  -f * Real.log (f / 2) - (1-f) * Real.log ((1-f) / 4)

theorem entropySlope : HasDerivAt entropy (-Real.log 2) (1/2) := by
  have x := hasDerivAt_id' (𝕜 := ℝ) (1/2)
  have y := x.const_sub 1
  have aux := (x.neg.mul ((x.div_const 2).log (by norm_num))).sub
    (y.mul ((y.div_const 4).log (by norm_num)))
  have h : Real.log ((1 - 1 / 2) / 4) = Real.log ((1 / 2) / 2) - Real.log 2 := by
    rw [← Real.log_div (by norm_num) (by norm_num)]
    norm_num
  convert aux using 1
  dsimp
  rw [h]
  ring

/-- Same price k and same additive derivative d in both backgrounds. -/
theorem fixedPrice (A B C A' B' C' k d : ℝ) (hk : k ≠ 0)
    (different : slope A B C ≠ slope A' B' C') :
    ¬ (deriv entropy (1/2) = k * deriv (mean A B C) (1/2) + d ∧
       deriv entropy (1/2) = k * deriv (mean A' B' C') (1/2) + d) := by
  rw [entropySlope.deriv, (meanSlope A B C _).deriv, (meanSlope A' B' C' _).deriv]
  rintro ⟨l,r⟩
  exact different (mul_left_cancel₀ hk (add_right_cancel (l.symm.trans r)))

assert_no_sorry invariant
assert_no_sorry necessary
assert_no_sorry propagation
assert_no_sorry lower
assert_no_sorry robust
assert_no_sorry meanSlope
assert_no_sorry entropySlope
assert_no_sorry fixedPrice

end
end Thread.Cross
