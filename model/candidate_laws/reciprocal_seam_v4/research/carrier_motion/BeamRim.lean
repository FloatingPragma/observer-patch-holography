import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/- Finite implications of a supplied stationary two-gain model.
   These identities do not supply the clock or survey the rims. -/
namespace ReciprocalSeamV4.BeamRim

def rate (H W C E U S A : ℝ) : ℝ := U*H + 2*W*S - 2*A*C + E

/-- The physical proper-window slope, including the received tag spacing. -/
theorem received (K W C Cw A B d E : ℝ) :
    (A+B)/2*K + (A-B)*C*(W-1) + 2*W*(A*(Cw-C)-d) + E =
    rate (K-2*C*(W-1)) W C E ((A+B)/2) (A*Cw-d) A := by
  unfold rate
  ring

theorem difference (H K W Z C E U S A : ℝ) :
    rate H W C E U S A - rate K Z C E U S A =
    (H-K)*U + 2*(W-Z)*S := by
  unfold rate
  ring

/-- Even arbitrarily many fixed-rim frequencies admit this ambiguity. -/
theorem hidden (H W C E Cw A B d e : ℝ) :
    rate H W C (E+2*e*C) (((A+e)+(B-e))/2) ((A+e)*Cw-(d+e*Cw)) (A+e) =
    rate H W C E ((A+B)/2) (A*Cw-d) A := by
  unfold rate
  ring

theorem volumeChange (p A B e : ℝ) :
    (1-p)*(A+e)+p*(B-e)-((1-p)*A+p*B) = (1-2*p)*e := by ring

theorem identify
    {h k b l x f U S A u s a : ℝ}
    (hk : h ≠ k) (hb : b ≠ 0) (hf : f ≠ 0)
    (atHome : h*U+b*S = h*u+b*s) (away : k*U+b*S = k*u+b*s)
    (radial : l*U-x*S+f*A = l*u-x*s+f*a) :
    U=u ∧ S=s ∧ A=a := by
  have hu : U=u := by
    apply mul_left_cancel₀ (sub_ne_zero.mpr hk)
    linarith
  subst u
  have hs : S=s := by
    apply mul_left_cancel₀ hb
    linarith
  subst s
  have ha : A=a := by
    apply mul_left_cancel₀ hf
    linarith
  exact ⟨rfl,rfl,ha⟩

/-- Two inter-rim differences with common clock and independent efficiencies
    cannot have the positive decreasing order of the single late branch. -/
theorem rejectLate {P Q U : ℝ} (h : P < 0) (k : Q < P)
    (two : 0 < P*U) : P*U < Q*U := by
  have n : U < 0 := by
    by_contra! hu
    exact (not_lt_of_ge (mul_nonpos_of_nonpos_of_nonneg h.le hu)) two
  exact mul_lt_mul_of_neg_right k n

/-- Difference of two fractional signed radar shifts eliminates the clock. -/
theorem ratio (L M F G U S A : ℝ) :
    (L*U-S+F*A)-(M*U-S+G*A) = (L-M)*U+(F-G)*A := by ring

/-- Moving every launch label along with the interrogation
    leaves every relative sweep power unchanged. -/
theorem translated (c k shift : ℤ) :
    (c+shift)-(k+shift) = c-k := by ring

/-- No identical pulse-centred answer can scale by a ratio of 17 to 15
    except a null answer. -/
theorem calibration (p q : ℝ) (same : p=q) (scale : 15*q=17*p) :
    p=0 ∧ q=0 := by constructor <;> linarith

assert_no_sorry translated
assert_no_sorry calibration
assert_no_sorry received
assert_no_sorry difference
assert_no_sorry hidden
assert_no_sorry volumeChange
assert_no_sorry identify
assert_no_sorry rejectLate
assert_no_sorry ratio

end ReciprocalSeamV4.BeamRim
