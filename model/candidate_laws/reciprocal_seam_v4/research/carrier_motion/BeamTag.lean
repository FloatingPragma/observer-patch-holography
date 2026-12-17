import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/- Finite readout algebra. Reflection of the guide and the static
   curvature identity are derived separately in beam_tag.md. -/
namespace ReciprocalSeamV4.BeamTag

def trial (p : ℤ → ℝ) (a b c : ℝ) (n : ℤ) :=
  a*p (n-330) + b*p (n-360) + c*p (n-390)

/-- The odd temporal component needs only two centrally recorded labels. -/
theorem reading {p : ℤ → ℝ} (mirror : ∀ t : ℤ, p t = p (1-t)) (a b c : ℝ) :
    trial p a b c 391 - trial p a b c 330 = (p 0 - p 61)*(c-a) := by
  have h1 : p 1 = p 0 := mirror 1
  have h2 : p 31 = p (-30) := mirror 31
  have h3 : p 61 = p (-60) := mirror 61
  change a*p 61 + b*p 31 + c*p 1 - (a*p 0 + b*p (-30) + c*p (-60)) = _
  rw [h1,h2,h3]
  ring

theorem energy {a b c : ℝ} (total : a+b+c=1) (E : ℝ) :
    a*(15*E/16) + b*E + c*(17*E/16) = E*(1+(c-a)/16) := by
  have he := congrArg (fun x : ℝ => E*x) total
  dsimp at he
  linarith

/-- Multiplicities of the nonzero eigenvalues after the cubic check. -/
theorem modes {x y : ℝ} (h : 7*x+12*y=19) (k : 49*x+144*y=193) :
    x=1 ∧ y=1 := by constructor <;> linarith

def early (a d : ℝ) := (1-a)*(1-d)
def middle (a d : ℝ) := a*(1-d)+(1-a)*d
def last (a d : ℝ) := a*d

theorem indistinguishable (a d : ℝ) :
    early a d = early d a ∧ middle a d = middle d a ∧ last a d = last d a := by
  unfold early middle last
  constructor
  · ring
  constructor <;> ring

theorem centroid (g a d : ℝ) :
    g*early a d + g*middle a d + g*last a d = g ∧
    3*g*early a d + 5*g*middle a d + 7*g*last a d = g*(3+2*a+2*d) := by
  unfold early middle last
  constructor <;> ring

/-- A separately identified scatter fraction fixes the delay and last bin. -/
theorem identify {g a d e : ℝ} (positive : g ≠ 0)
    (same : g*(3+2*a+2*d) = g*(3+2*a+2*e)) : d=e ∧ last a d = a*e := by
  have h := mul_left_cancel₀ positive same
  have eq : d=e := by linarith
  exact ⟨eq,by rw [eq]; rfl⟩

/-- The prompt weight is 32/2048 and the largest other eigenvalue 12/2048. -/
theorem lateShare {f a : ℝ} (lower : 0 ≤ f) (upper : f ≤ 12/2048)
    (share : (1/64+f)*a=f) : a ≤ 3/11 := by
  by_contra! bad
  have h := mul_lt_mul_of_pos_left bad (show (0:ℝ)<1/64+f by linarith)
  linarith

/-- In the reverse triangle inequality, x is the norm of the
    delay-law difference, y is the observed norm plus calibration error. -/
theorem stable {a x y : ℝ} (late : a ≤ 3/11) (norm : 0 ≤ x)
    (reverse : (1-a)*x ≤ y+a*x) : x ≤ 11/5*y := by
  linarith [mul_le_mul_of_nonneg_right late norm]

def mass (A B r : ℝ) := B+(A-B)*r^2
def inward (A B r : ℝ) := A+2*(B-A)*r^2

/-- Static angular Weyl formula multiplied by 3 r³ h.
    The two derivatives here are M' and D' for the two responses. -/
theorem curvature (A B r : ℝ) :
    3*(1-r^2)*(mass A B r + inward A B r)
      -r*(1-r^2)*(2*(A-B)*r+4*(B-A)*r)
      +r^2*(inward A B r - mass A B r + r*(2*(A-B)*r)) =
        3*(1-r^2)*(A+B) := by
  unfold mass inward
  ring

/-- Conditional central kernel at radius one quarter. -/
theorem held (A B : ℝ) :
    (1-(1/4:ℝ)^2)*(A+B)/(1/4:ℝ)^3 = 120*inward A B (1/2) := by
  unfold inward
  ring

theorem nullMode {A B : ℝ} (null : A+B=0) (r p : ℝ) :
    inward A B r = A*(1-4*r^2) ∧ (1-p)*A+p*B = (1-2*p)*A := by
  have h : B = -A := by linarith
  rw [h]
  unfold inward
  constructor <;> ring

assert_no_sorry reading
assert_no_sorry energy
assert_no_sorry modes
assert_no_sorry indistinguishable
assert_no_sorry centroid
assert_no_sorry identify
assert_no_sorry lateShare
assert_no_sorry stable
assert_no_sorry curvature
assert_no_sorry held
assert_no_sorry nullMode

end ReciprocalSeamV4.BeamTag
