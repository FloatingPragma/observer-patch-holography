import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-!
Exact local readings for the signed electric phase. The native charge
differences supply the harmonic support. No retarded kernel or physical
mass identification is assumed in these algebraic identities.
-/

namespace ReciprocalSeam.Inertia
noncomputable section
set_option autoImplicit false

/-- The argument is the cosine of the imposed phase. -/
def line (a b c d x : ℝ) : ℝ :=
  a + b*x + c*(4*x^3-3*x) + d*(8*x^4-8*x^2+1)

def four (f : ℝ → ℝ) :=
  (43*f 1 - 48*f (1/2) - 16*f (-1/2) + 21*f (-1))/6

def three (f : ℝ → ℝ) :=
  (-113*f 1 - 512*f (-3/4) + 625*f (-2/5))/21

theorem exact_scans (a b c d : ℝ) :
    four (line a b c d) = b+9*c+16*d ∧
    three (line a b c d) = b+9*c+16*d := by
  unfold four three line
  constructor <;> ring

/-- Two of four source owners change flux. The other two leave the
off-diagonal term unchanged. Diagonal contributions are constant. -/
def source (a b c d x : ℝ) :=
  a + (b+c+d)/2 + line 0 b c d x / 2

/-- Two of six possible phase sites distinguish the two parents of
one landing. The coefficient includes the matching port normalization. -/
def probe (b c d x : ℝ) :=
  1/3 + (2/9) * (2*(b+c+d) + line 0 b c d x)/3

theorem readers (a b c d u v w : ℝ) :
    2*four (source a b c d) = b+9*c+16*d ∧
    2*three (source a b c d) = b+9*c+16*d ∧
    (27/2)*four (probe u v w) = u+9*v+16*w ∧
    (27/2)*three (probe u v w) = u+9*v+16*w := by
  unfold four three source probe line
  refine ⟨?_, ?_, ?_, ?_⟩ <;> ring

/-- The off-diagonal one-step probability and dephased three-step
probability yield the two coherence factors before any cone limit. -/
theorem moments (b f g : ℝ) :
    (9*((3 + 2*b*f)/9) - 3)/2 = b*f ∧
    (729*((87 + 6*g)/729) - 87)/6 = g := by
  constructor <;> ring

assert_no_sorry exact_scans
assert_no_sorry readers
assert_no_sorry moments
end
end ReciprocalSeam.Inertia
