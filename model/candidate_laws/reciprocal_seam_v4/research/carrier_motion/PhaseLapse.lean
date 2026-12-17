import Mathlib.Data.Real.Basic
import Mathlib.Algebra.Group.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Finite identities for the interferometer, comparison of waits, and meter. -/
namespace ReciprocalSeamV4.PhaseLapse

def prob (x y : ℝ) : ℝ := x^2+y^2

/-- Four return probabilities supply both real components of conj(a)b. -/
theorem fringe (x y u v : ℝ) :
    (prob (x+u) (y+v) - prob (x-u) (y-v))/4 = x*u+y*v ∧
    (prob (x+v) (y-u) - prob (x-v) (y+u))/4 = x*v-y*u := by
  unfold prob
  constructor <;> ring

/-- One more group contributes a single clock factor even if it contains
two retentions. The factors here are the normalized phases. -/
theorem retain {G : Type*} [CommGroup G] (clock a b : G) :
    clock * ((clock*a)/clock) * ((clock*b)/clock) = clock*(a*b) := by
  rw [mul_div_cancel_left, mul_div_cancel_left, mul_assoc]

/-- Once incident retentions are fixed, power separation identifies a wait. -/
theorem waitUnique {G : Type*} [Group G] (clock neighbours : G) (limit m n : ℕ)
    (sep : ∀ i j : ℕ, i ≤ limit → j ≤ limit → clock^i=clock^j → i=j)
    (a : m ≤ limit) (b : n ≤ limit)
    (h : clock^m * neighbours=clock^n * neighbours) : m=n :=
  sep m n a b (mul_right_cancel h)

/-- Moving one common diagonal choice through a product. -/
theorem commonFrame {G : Type*} [Group G] (q a b : G) :
    (q*a*q⁻¹)*(q*b*q⁻¹)=q*(a*b)*q⁻¹ := by
  simp only [mul_assoc, inv_mul_cancel_left]

theorem repeated {G : Type*} [Group G] (q f : G) (n : ℕ) :
    (q*f*q⁻¹)^n=q*f^n*q⁻¹ := by
  induction n with
  | zero => simp
  | succ n ih => rw [pow_succ, ih, commonFrame, pow_succ]

/-- Contrast remaining after dephasing the three-preparation reference.
x and y are the one and two visit transfer probabilities. -/
theorem reference (x y c tilt : ℝ)
    (hy : y=2*x*(1+c)) (hx : 2*x=(1-tilt^2)*(1-c)) :
    1-2*c*(1-2*x)+(1-2*y)= (2-2*c)*tilt^2 := by
  rw [hy]
  linarith

/-- A matched charge excursion eliminates the unknown electric background. -/
theorem matchedMeter (p e j s : ℝ) :
    -p*((e+s+j)^2-(e+s)^2) - (-p*((e+j)^2-e^2)) = -2*p*j*s := by
  ring

/-- A single nonzero contrast common to the two meter copies cancels. -/
theorem meterRatio {K : Type*} [Field K] (z a : K) (hz : z ≠ 0) :
    a*z/z=a := mul_div_cancel_right₀ a hz

/-- Disjoint error intervals on the measured component separate readings. -/
theorem separate (a b x r s : ℝ) (ordered : r+s < b-a)
    (hx : |x-a| ≤ r) : s < |x-b| := by
  have h₁ := (abs_le.mp hx).2
  have h₂ := neg_le_abs (x-b)
  linarith

assert_no_sorry fringe
assert_no_sorry retain
assert_no_sorry waitUnique
assert_no_sorry commonFrame
assert_no_sorry repeated
assert_no_sorry reference
assert_no_sorry matchedMeter
assert_no_sorry meterRatio
assert_no_sorry separate
end ReciprocalSeamV4.PhaseLapse
