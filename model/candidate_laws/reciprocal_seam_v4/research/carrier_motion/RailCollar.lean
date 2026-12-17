import Mathlib.Data.Matrix.Mul
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Abel
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeamV4.RailCollar
open Matrix

variable {I O R T V E A : Type} [Fintype I] [Fintype O] [Fintype R]

/-- The corrected first and second crossing equations recover the first interior
profile. Only the sum of the two left reconstruction blocks must be the identity. -/
theorem twoVisits [DecidableEq I]
    (S : Matrix R I ℝ) (U D : Matrix I I ℝ) (B : Matrix I O ℝ)
    (L M : Matrix I R ℝ) (x y : I → ℝ) (f : O → ℝ)
    (advance : D *ᵥ y = U *ᵥ x + B *ᵥ f)
    (inverse : L * S + M * (S * U) = 1) :
    L *ᵥ (S *ᵥ x) + M *ᵥ (S *ᵥ (D *ᵥ y) - S *ᵥ (B *ᵥ f)) = x := by
  rw [advance, mulVec_add, add_sub_cancel_right, mulVec_mulVec,
    mulVec_mulVec, mulVec_mulVec, Matrix.mul_assoc, ← add_mulVec, inverse, one_mulVec]

/-- At the fourth record the missing third exterior value can change the belt.
It cannot change any row in the projection whose direct drive vanishes. -/
theorem heldVisit (P : Matrix T I ℝ) (W : Matrix I O ℝ)
    (u : I → ℝ) (f : O → ℝ) (shield : P * W = 0) :
    P *ᵥ (u + W *ᵥ f) = P *ᵥ u := by
  rw [mulVec_add, mulVec_mulVec, shield, zero_mulVec, add_zero]

/-- A dual row that multiplies the turn matrix into a multiple of d gives a
turn-independent integer reading. Column matrices avoid a choice of row order. -/
theorem turns (K : Matrix I I ℤ) (w : Matrix Unit I ℤ)
    (m n : I → ℤ) (d : ℤ) (j : I)
    (dual : ∀ z : I → ℤ, ((w * K) *ᵥ z) () = d * z j) :
    (w *ᵥ (m + K *ᵥ n)) () % d = (w *ᵥ m) () % d := by
  rw [mulVec_add, mulVec_mulVec, Pi.add_apply, dual, Int.add_mul_emod_self_left]

/-- If the measured changes for a matching are injective modulo d, subtracting
two readings with arbitrary integral shifts gives the same change. -/
theorem sameChange {C : Type} (d : ℤ) (code : C → ℤ)
    (separates : Function.Injective (fun x => code x % d))
    (x y : C) (u v : ℤ) (eq : code x + d * u = code y + d * v) : x = y := by
  apply separates
  have h := congrArg (fun t => t % d) eq
  simpa only [Int.add_mul_emod_self_left] using h

variable [Fintype V] [Fintype E]

/-- Subtree sums are the unique integrated current of a conserved change.
B is incidence (destination positive), P is membership in the cut-off subtree.
The second identity subtracts the whole excess at the root. -/
theorem treeCurrent [DecidableEq E] (B : Matrix E V ℝ) (P : Matrix V E ℝ)
    (p : V → ℝ) (bp : B * P = 1) (balanced : (P * B)ᵀ *ᵥ p = p) :
    ∃! j : E → ℝ, Bᵀ *ᵥ j = p := by
  refine ⟨Pᵀ *ᵥ p, ?_, ?_⟩
  · change Bᵀ *ᵥ (Pᵀ *ᵥ p) = p
    rw [mulVec_mulVec, ← transpose_mul, balanced]
  · intro j hj
    rw [← hj, mulVec_mulVec, ← transpose_mul, bp, transpose_one, one_mulVec]

/-- For any coordinate survey, all displacement components are recovered from
that same net current by weighting the oriented segment vectors. -/
theorem meanMotion (B : Matrix E V ℝ) (X : Matrix V A ℝ)
    (j : E → ℝ) (p : V → ℝ) (balance : Bᵀ *ᵥ j = p) :
    (B * X)ᵀ *ᵥ j = Xᵀ *ᵥ p := by
  rw [transpose_mul, ← mulVec_mulVec, balance]

omit [Fintype V] in
/-- After resolving each directional triple, its calibrated inverse Gram gives
the same home Gram as any realization of the three directions. -/
theorem pooledGram [Fintype A] [DecidableEq A]
    (L : Matrix V E ℝ) (X : Matrix E A ℝ) (D : Matrix R A ℝ)
    (M : Matrix R R ℝ) (Z : Matrix E R ℝ)
    (response : Z = X * Dᵀ) (calibration : Dᵀ * M * D = 1) :
    (L * Z) * M * (L * Z)ᵀ = (L * X) * (L * X)ᵀ := by
  rw [response, ← Matrix.mul_assoc L X Dᵀ, transpose_mul (L * X) Dᵀ,
      transpose_transpose, Matrix.mul_assoc (L * X) Dᵀ M, Matrix.mul_assoc,
      ← Matrix.mul_assoc (Dᵀ * M) D, calibration, Matrix.one_mul]

omit [Fintype O] [Fintype R] in
/-- A silent home supports arbitrary changes in its row of the comparison table. -/
theorem invisible (U : Matrix O E ℝ) (Z : Matrix E R ℝ) (u : E → ℝ) (s : R → ℝ)
    (quiet : U *ᵥ u = 0) :
    U * (Z + Matrix.vecMulVec u s) = U * Z := by
  rw [Matrix.mul_add, Matrix.mul_vecMulVec, quiet, Matrix.zero_vecMulVec, add_zero]

/-- Two stopped copies separate the two endpoint answers whenever their
weights change in ratio. The common contribution of all other homes cancels. -/
theorem twoEnds (a b c d x y u v : ℝ) (det : a*d - b*c ≠ 0)
    (first : a*x - b*y = a*u - b*v)
    (second : c*x - d*y = c*u - d*v) : x = u ∧ y = v := by
  have h : (a*d-b*c)*(x-u) = 0 := by
    calc
      _ = d*((a*x-b*y)-(a*u-b*v))-b*((c*x-d*y)-(c*u-d*v)) := by ring
      _ = 0 := by rw [first, second]; ring
  have k : (a*d-b*c)*(y-v) = 0 := by
    calc
      _ = c*((a*x-b*y)-(a*u-b*v))-a*((c*x-d*y)-(c*u-d*v)) := by ring
      _ = 0 := by rw [first, second]; ring
  exact ⟨sub_eq_zero.mp ((mul_eq_zero.mp h).resolve_left det),
    sub_eq_zero.mp ((mul_eq_zero.mp k).resolve_left det)⟩

/-- The sign-reversing part of one link and the difference of the two
sign-preserving parts have no common additive detector response. -/
theorem commonOffset (a b c d k : ℝ) :
    ((a+k)-(b+k))/2 = (a-b)/2 ∧
    ((a+k)+(b+k))/2 - ((c+k)+(d+k))/2 = (a+b)/2 - (c+d)/2 := by
  constructor <;> ring

omit [Fintype E] in
/-- The two orientations give the same distance data when the common
component is orthogonal to every difference. -/
theorem bothCharts [Fintype A] (P H : Matrix E A ℝ)
    (orth : P * Hᵀ = 0) :
    (P+H) * (P+H)ᵀ = (P-H) * (P-H)ᵀ := by
  have other : H * Pᵀ = 0 := by
    rw [← transpose_transpose H, ← transpose_mul, orth, transpose_zero]
  rw [transpose_add, transpose_sub, Matrix.mul_add, Matrix.mul_sub,
    Matrix.add_mul, Matrix.add_mul, Matrix.sub_mul, Matrix.sub_mul, orth, other]
  abel

/-- The Q signed action profile paired to the two negative faces. f values
are averages in units of cN. The last allowance is specific to the face with
no registered material vertex. Distances are rounded upward in millionths. -/
theorem localSupport (s r t f0 f1 f2 f3 f6 f10 f12 f13 f14 : ℝ)
    (c20 : 1000000 * (f2 - f0 - 2*r) ≤ 3546507*s)
    (c30 : 1000000 * (f3 - f0 - 2*r) ≤ 3387055*s)
    (c31 : 1000000 * (f3 - f1 - 2*r) ≤ 4501221*s)
    (c61 : 1000000 * (f6 - f1 - 2*r) ≤ 2383964*s)
    (c100 : 1000000 * (f10 - f0 - 2*r) ≤ 3546507*s)
    (c120 : 1000000 * (f12 - f0 - 2*r - t) ≤ 3546507*s)
    (c131 : 1000000 * (f13 - f1 - 2*r) ≤ 4501221*s)
    (c141 : 1000000 * (f14 - f1 - 2*r) ≤ 2383964*s) :
    1000000 * (-32*f0-34*f1+2*f2+52*f3+2*f6+2*f10+4*f12+2*f13+2*f14) ≤
    254233862*s + 132000000*r + 4000000*t := by
  linarith only [c20, c30, c31, c61, c100, c120, c131, c141]

/-- Necessary lengths for a unit action transfer at Q. The common slack and
the extra slack for face 12 vanish in the strict local assignment. -/
theorem supportTests (s r t : ℝ)
    (demand : 965059000 < 254233862*s + 132000000*r + 4000000*t) :
    (r = 0 → t = 0 → 37959 < 10000*s) ∧
    (s = 1 → t = 0 → 5385 < 1000*r) ∧
    (s = 1 → r = 0 → 17770 < 100*t) := by
  refine ⟨?_, ?_, ?_⟩ <;> intro h k <;> linarith

assert_no_sorry localSupport
assert_no_sorry supportTests
assert_no_sorry twoEnds
assert_no_sorry commonOffset
assert_no_sorry bothCharts
assert_no_sorry pooledGram
assert_no_sorry invisible
assert_no_sorry twoVisits
assert_no_sorry heldVisit
assert_no_sorry turns
assert_no_sorry sameChange
assert_no_sorry treeCurrent
assert_no_sorry meanMotion

end ReciprocalSeamV4.RailCollar
