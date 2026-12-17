import Mathlib.Data.Matrix.Mul
import Mathlib.Algebra.Module.LinearMap.Basic
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeamV4.RailRadiation

open Matrix

variable {I O D : Type} [Fintype O] [Fintype I]

/-- Radial pulse zero carries the primary profile. Later slots carry its dual. -/
def primary (L : Matrix O I ℝ) (t : ℕ) : Matrix O I ℝ :=
  if t = 0 then L else 0

def dual (W : Matrix O I ℝ) (K : ℕ → Matrix I I ℝ) (n : ℕ) : Matrix O I ℝ :=
  W * (K n)ᵀ

/-- Pair the translated shell trains in the real symplectic form. -/
theorem shellTable [DecidableEq I] (L W : Matrix O I ℝ)
    (K : ℕ → Matrix I I ℝ) (h n : ℕ) (pos : 0 < n) (inside : n ≤ h)
    (reciprocal : Wᵀ * L = 1) :
    (∑ t ∈ Finset.range (h + 1 - n),
      ((dual W K (t+n))ᵀ * primary L t -
       (primary L (t+n))ᵀ * dual W K t)) = K n := by
  have hn : 0 ∈ Finset.range (h + 1 - n) := Finset.mem_range.mpr (by omega)
  rw [Finset.sum_eq_single_of_mem 0 hn]
  · simp [dual, primary, pos.ne', Matrix.mul_assoc, reciprocal]
  · intro k _ hk
    simp [primary, hk]

/-- The terminal diagonal block in a monic layer basis is invisible if the
two vectors in the measured moment do not both reach that layer. -/
theorem unseenBlock (B : Matrix D I ℝ) (Z : Matrix D D ℝ) [Fintype D]
    (x y : Matrix I I ℝ) (left : B * x = 0 ∨ B * y = 0) :
    xᵀ * (Bᵀ * Z * B) * y = 0 := by
  have eq : xᵀ * (Bᵀ * Z * B) * y = (B * x)ᵀ * Z * (B * y) := by
    simp [Matrix.mul_assoc]
  rw [eq]
  rcases left with h|h <;> simp [h]

/-- The extremal trial in each directional block inequality is obtained
by cancelling its square. -/
theorem lastMoment (m lo hi : ℝ) (a b : Type) (x : a) (y : b)
    (f : a → ℝ) (g : b → ℝ) (hx : f x = 0) (hy : g y = 0)
    (lower : ∀ t, 0 ≤ f t + m - lo)
    (upper : ∀ t, 0 ≤ g t + hi - m) :
    lo ≤ m ∧ m ≤ hi := by
  constructor
  · linarith [lower x]
  · linarith [upper y]

/-- Push the interval through the leading Chebyshev coefficient, including
the central forecast for a signed detector combination. -/
theorem forecast (m lo hi c r : ℝ) (hr : 0 ≤ r) (h : lo ≤ m ∧ m ≤ hi) :
    let mid := c + r * (hi + lo)
    let radius := r * (hi - lo)
    mid - radius ≤ c + 2*r*m ∧ c + 2*r*m ≤ mid + radius := by
  dsimp
  constructor <;> nlinarith [mul_nonneg hr (sub_nonneg.mpr h.1),
    mul_nonneg hr (sub_nonneg.mpr h.2)]

/-- Stable offsets cancel between the two directed recordings. -/
theorem reciprocalRange (d t u a b r : ℝ)
    (forward : d ≤ t + a - b + 2*r)
    (backward : d ≤ u + b - a + 2*r) :
    d ≤ (t+u)/2 + 2*r := by linarith

/-- A signal crossing the gap on the first visit and a seventh return require
padding even when the material length is allowed to vary. -/
theorem padding (a l r t : ℝ) (ha : 0 ≤ a)
    (reach : a*l ≤ t + 2*r) (late : 7*t ≤ l + 2*r) :
    (7*a - 1)*t ≤ 2*(a+1)*r := by
  nlinarith [mul_le_mul_of_nonneg_left late ha]

/-- Change AD alone while the energy reference stays fixed. -/
theorem exterior (d e f g k : ℝ) :
    ((e + f - k - g)/2 - (e + f - d - g)/2) = -((k-g) - (d-g))/2 := by
  ring

/-- The j-th centred average can be read from visits t through t+2j. -/
noncomputable def meanWindow (f : ℕ → ℝ) : ℕ → ℕ → ℝ
  | 0, t => f t
  | j+1, t => (meanWindow f j t + meanWindow f j (t+2)) / 2

/-- A measured recurrence equates centred temporal averages and successive
transfer powers. The second argument of g is the field visit index. -/
theorem windowPowers (g : ℕ → ℕ → ℝ)
    (wave : ∀ j t, (g j t + g j (t+2)) / 2 = g (j+1) (t+1)) (j t : ℕ) :
    meanWindow (g 0) j t = g j (t+j) := by
  induction j generalizing t with
  | zero => rfl
  | succ j ih =>
    rw [meanWindow, ih, ih, show t + 2 + j = t + j + 2 by omega, wave,
      show t + j + 1 = t + (j + 1) by omega]

/-- Separation on the three integer launch axes, before rounding. -/
theorem threeLetters (a b e q k g : ℝ)
    (h₁ : 18*q = -a-b) (h₂ : 9*k = -a+b) (h₃ : 162*g = -22*a-2*b-e) :
    -9*q-9*k/2 = a ∧ -9*q+9*k/2 = b ∧ -162*g-22*a-2*b = e := by
  constructor
  · linarith
  constructor <;> linarith

/-- Compare a paired magnetic pulse with the measured gain circulation.
Here r, u and p are one displacement at the previous, present and next
field visits. Only the two indicated conservation identities are needed. -/
theorem gainIdentity {V : Type} [AddCommGroup V] [Module ℝ V]
    (B : V →ₗ[ℝ] V →ₗ[ℝ] ℝ) (u r p : V)
    (equal : B r r = B u u) (shift : B r u = B u p) :
    B ((54 : ℝ) • (r-u)) ((54 : ℝ) • (r-u)) =
      162 * B u ((18 : ℝ) • (u + u - p - r)) := by
  simp only [map_smul, LinearMap.smul_apply, smul_eq_mul, map_sub, map_add,
    LinearMap.sub_apply, equal, shift]
  ring

/-- A four-unit exchange. In the four-corner contrast all linear and
constant contributions disappear. -/
theorem mixedCost {V : Type} [AddCommGroup V] [Module ℝ V]
    (B : V →ₗ[ℝ] V →ₗ[ℝ] ℝ) (u a l : V) (symm : B l u = B u l) :
    let q := fun v => B v v
    (q (a+l+(4 : ℝ) • u) - q (a+l) - q (a+(4 : ℝ) • u) + q a)/2 =
      4 * B u l := by
  dsimp
  simp only [map_smul, LinearMap.smul_apply, smul_eq_mul, map_add,
    LinearMap.add_apply, symm]
  ring

/-- Nine samples at each slot determine the current coefficient if the
delayed column is computed from the preceding slots alone. -/
theorem recoverTrain {U Y : Type} [AddGroup Y]
    (A : U → Y) (injective : Function.Injective A)
    (tail : ℕ → (ℕ → U) → Y)
    (past : ∀ n f g, (∀ i < n, f i = g i) → tail n f = tail n g)
    (f g : ℕ → U) (H : ℕ)
    (same : ∀ n < H, A (f n) + tail n f = A (g n) + tail n g) :
    ∀ n < H, f n = g n := by
  intro n
  induction n using Nat.strong_induction_on with
  | h n ih =>
    intro hn
    have ht := past n f g (fun i hi => ih i hi (lt_trans hi hn))
    have eq := same n hn
    rw [ht] at eq
    exact injective (add_right_cancel eq)

/-- Any nonzero common gain cancels from the curvature reading. -/
theorem incomingCurvature (C h q a b d : ℝ) (ha : a ≠ 0)
    (dipole : b = a*C) (quad : d = a*(q+3*C^2-h)) :
    b/a = C ∧ q + 3*(b/a)^2 - d/a = h := by
  rw [dipole, quad]
  constructor
  · field_simp
  · field_simp
    ring

/-- One stable quadrupole gain is enough. The two off-centre samples
differ only in the sign of the odd derivative. -/
theorem threeSamples (p u z q C h g l o r : ℝ)
    (left : l = g * (-z - 3*C*u - (3*C^2-h)*p))
    (mid : o = g * (-q - 3*C^2 + h))
    (right : r = g * (-z + 3*C*u - (3*C^2-h)*p)) :
    p*o - (l+r)/2 = g*(z-p*q) ∧
    r-l = 6*u*g*C ∧ o + g*(q + 3*C^2) = g*h := by
  rw [left, mid, right]
  constructor
  · ring
  constructor <;> ring

/-- If a pair of projected response tables has a left inverse, a common
launch with two pilot traces must vanish. -/
theorem sharedPilot {H K : Type} [Fintype H] [Fintype K]
    [DecidableEq I] (A : Matrix O I ℝ) (Y : Matrix O K ℝ)
    (D : Matrix H O ℝ) (L : Matrix I H ℝ) (x : I → ℝ) (a : K → ℝ)
    (reject : D * Y = 0) (independent : L * (D * A) = 1)
    (trace : A *ᵥ x = Y *ᵥ a) : x = 0 := by
  have h := congrArg (fun z => L *ᵥ (D *ᵥ z)) trace
  simpa only [mulVec_mulVec, independent, reject, one_mulVec, zero_mulVec, mulVec_zero]
    using h

/-- A signed row with zero response on every calibrated launch
returns the same residual after any proposed common subtraction. -/
theorem pairedResidual (A : Matrix O I ℝ) (w : Matrix Unit O ℝ)
    (zero : w * A = 0) (y : O → ℝ) (v : I → ℝ) :
    w *ᵥ (y - A *ᵥ v) = w *ᵥ y := by
  rw [mulVec_sub, mulVec_mulVec, zero, zero_mulVec, sub_zero]

assert_no_sorry sharedPilot
assert_no_sorry pairedResidual
assert_no_sorry threeSamples
assert_no_sorry recoverTrain
assert_no_sorry incomingCurvature
assert_no_sorry gainIdentity
assert_no_sorry mixedCost
assert_no_sorry windowPowers
assert_no_sorry threeLetters
assert_no_sorry shellTable
assert_no_sorry unseenBlock
assert_no_sorry lastMoment
assert_no_sorry forecast
assert_no_sorry reciprocalRange
assert_no_sorry padding
assert_no_sorry exterior

end ReciprocalSeamV4.RailRadiation
