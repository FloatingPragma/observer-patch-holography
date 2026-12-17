import Mathlib.LinearAlgebra.Matrix.Rank
import Mathlib.LinearAlgebra.Matrix.Notation
import Mathlib.Data.Real.Sqrt
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-!
# Local holographic reconstruction from surface comparisons

A home is a distinguishable question. The input has no spatial coordinates.
G is a centered Gram table read from paired signs. P takes three differences
from the common reference. The three positive pivots and the row-span check
are finite tests on this table. D and B are the sharp surface calibration
and its right inverse. Y has one row per matched record.

The observer uses row vectors. Times on each record are elapsed from the
observer's own origin. The conversion between positive clock units does
not choose a physical second or imply a general law of propagation.
-/

noncomputable section
namespace OPH.EinsteinBranch.SurfaceHistory
open Matrix
abbrev Ax := Fin 3
abbrev Frame := Matrix Ax Ax ℝ

/-- A calibration of the three anchors. Only a three by three measured
table appears here. The remaining homes will be predictions. -/
structure Axes (M : Frame) where
  A : Frame
  B : Frame
  left : B * A = 1
  right : A * B = 1
  gram : A * Aᵀ = M

/-- The positive residual variances of three successive comparisons
give a Euclidean factor without assuming a list of spatial directions. -/
theorem anchors (a b c d e f : ℝ)
    (h₀ : 0 < a)
    (h₁ : 0 < d - (b / √a)^2)
    (h₂ : 0 < f - (c / √a)^2 -
        ((e - (b / √a)*(c / √a)) / √(d - (b / √a)^2))^2) :
    Nonempty (Axes !![a,b,c; b,d,e; c,e,f]) := by
  let x := √a
  let u := b/x
  let v := c/x
  let y := √(d-u^2)
  let w := (e-u*v)/y
  let z := √(f-v^2-w^2)
  have hx : 0 < x := Real.sqrt_pos.mpr h₀
  have hy : 0 < y := Real.sqrt_pos.mpr h₁
  have hz : 0 < z := Real.sqrt_pos.mpr h₂
  have xx : x*x = a := Real.mul_self_sqrt h₀.le
  have yy : y*y = d-u^2 := Real.mul_self_sqrt h₁.le
  have zz : z*z = f-v^2-w^2 := Real.mul_self_sqrt h₂.le
  have ux : u*x = b := div_mul_cancel₀ _ hx.ne'
  have vx : v*x = c := div_mul_cancel₀ _ hx.ne'
  have wy : w*y = e-u*v := div_mul_cancel₀ _ hy.ne'
  let A : Frame := !![x,0,0; u,y,0; v,w,z]
  have det : IsUnit A.det := by
    have eq : A.det = x*y*z := by
      simp [A, Matrix.det_fin_three, mul_assoc]
    rw [eq]
    exact (mul_pos (mul_pos hx hy) hz).ne'.isUnit
  refine ⟨A, A⁻¹, Matrix.nonsing_inv_mul A det, Matrix.mul_nonsing_inv A det, ?_⟩
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [A, Matrix.mul_apply, Fin.sum_univ_three] <;>
    nlinarith only [xx, yy, zz, ux, vx, wy]

variable {I : Type} [Fintype I]

/-- Centered paired-sign table G, a row selector P, and coefficients K
certifying that the three selected rows span all rows of G. -/
structure Survey (I : Type) [Fintype I] where
  G : Matrix I I ℝ
  P : Matrix Ax I ℝ
  K : Matrix I Ax ℝ
  symm : Gᵀ = G
  spanRows : K * (P * G) = G

namespace Survey
variable (s : Survey I)

def block := s.P * s.G * s.Pᵀ

/-- Every row, including a held home, is decoded in the same way. -/
def position (a : Axes s.block) := s.K * a.A

theorem gram (a : Axes s.block) : s.position a * (s.position a)ᵀ = s.G := by
  have t := congrArg Matrix.transpose s.spanRows
  simp only [transpose_mul, s.symm, Matrix.mul_assoc] at t
  unfold position
  rw [transpose_mul, Matrix.mul_assoc, ← Matrix.mul_assoc a.A, a.gram]
  unfold block
  rw [← Matrix.mul_assoc, ← Matrix.mul_assoc, s.spanRows, Matrix.mul_assoc]
  exact t

/-- The anchor inverse also computes K from the measured Gram entries. -/
theorem coefficients (a : Axes s.block) :
    s.K = s.G * s.Pᵀ * a.Bᵀ * a.B := by
  calc
    s.K = s.K * (s.block * a.Bᵀ * a.B) := by
      have h : a.Aᵀ * a.Bᵀ = 1 := by rw [← transpose_mul, a.left, transpose_one]
      have step := congrArg (fun M : Frame => M * a.Bᵀ * a.B) a.gram
      dsimp only at step
      rw [Matrix.mul_assoc a.A, h, Matrix.mul_one, a.right] at step
      rw [← step, Matrix.mul_one]
    _ = _ := by
      unfold block
      rw [← Matrix.mul_assoc, ← Matrix.mul_assoc, ← Matrix.mul_assoc, s.spanRows]

/-- A nonzero third pivot excludes every two-dimensional representation,
even one unrelated to the trit alphabet. -/
theorem rank_three (a : Axes s.block) : s.G.rank = 3 := by
  have h : a.B * s.block * a.Bᵀ = 1 := by
    have step := congrArg (fun M : Frame => a.B * M * a.Bᵀ) a.gram
    dsimp only at step
    rw [← Matrix.mul_assoc, a.left, Matrix.one_mul, ← transpose_mul,
        a.left, transpose_one] at step
    exact step.symm
  have lo := (rank_mul_le_left (a.B * s.block) a.Bᵀ).trans
    ((rank_mul_le_right a.B s.block).trans
      ((rank_mul_le_left (s.P * s.G) s.Pᵀ).trans (rank_mul_le_right s.P s.G)))
  rw [h, Matrix.rank_one, Fintype.card_fin] at lo
  have hi := (rank_mul_le_left s.K (s.P * s.G)).trans s.K.rank_le_card_width
  rw [s.spanRows, Fintype.card_fin] at hi
  exact le_antisymm hi lo

theorem no_plane (a : Axes s.block) (X : Matrix I (Fin 2) ℝ) :
    X * Xᵀ ≠ s.G := by
  intro eq
  have h := (rank_mul_le_left X Xᵀ).trans X.rank_le_card_width
  rw [eq, s.rank_three a, Fintype.card_fin] at h
  omega

/-- Angular and squared-range predictions relative to *any* surveyed home. -/
theorem inside (a : Axes s.block) (r i j : I) :
    ∑ k, (s.position a i k - s.position a r k) *
      (s.position a j k - s.position a r k) =
        s.G i j - s.G i r - s.G r j + s.G r r := by
  have law (x y : I) :
      ∑ k, s.position a x k * s.position a y k = s.G x y := by
    exact congrArg (fun Z => Z x y) (s.gram a)
  simp only [sub_mul, mul_sub, Finset.sum_sub_distrib, law]
  ring

theorem frame (a b : Axes s.block) :
    (a.B * b.A) * (a.B * b.A)ᵀ = 1 ∧
    s.position a * (a.B * b.A) = s.position b := by
  constructor
  · rw [transpose_mul, Matrix.mul_assoc, ← Matrix.mul_assoc b.A,
      b.gram.trans a.gram.symm, ← Matrix.mul_assoc a.B, ← Matrix.mul_assoc a.B,
      a.left, Matrix.one_mul, ← transpose_mul, a.left, transpose_one]
  · unfold position
    rw [Matrix.mul_assoc, ← Matrix.mul_assoc a.A, a.right, Matrix.one_mul]

end Survey

/-- D is the calibrated sharp response on the surface channels.
Y contains their observed means. The two tests are entirely on records. -/
structure Panel (T I J : Type) [Fintype I] [DecidableEq I] [Fintype J] where
  D : Matrix I J ℝ
  B : Matrix J I ℝ
  Y : Matrix T J ℝ
  resolves : D * B = 1
  fits : Y * B * D = Y
  tick : ℝ
  positive : 0 < tick

variable {T J L : Type} [DecidableEq I] [Fintype J] [Fintype L]
namespace Panel
variable (p : Panel T I J)

def weights := p.Y * p.B

theorem only_reading :
    ∃! W : Matrix T I ℝ, W * p.D = p.Y := by
  refine ⟨p.weights, p.fits, ?_⟩
  intro W h
  unfold weights
  rw [← h, Matrix.mul_assoc, p.resolves, Matrix.mul_one]

def view (s : Survey I) (a : Axes s.block) := p.weights * s.position a

/-- Each row is a displacement per tick between two named marks.
Only the difference operator, never a common time origin, enters. -/
def rate {U : Type} [Fintype T] (s : Survey I) (a : Axes s.block)
    (diff : Matrix U T ℝ) := p.tick⁻¹ • (diff * p.view s a)

end Panel

/-- One inverse for all surface histories on a common registration.
A withheld channel prediction is made in Q's raw measurement units.
No match of inferred coordinates, rates or weights is assumed. -/
theorem reconstruct {U : Type} [Fintype T] (s : Survey I) (a b : Axes s.block)
    (p : Panel T I J) (q : Panel T I L)
    (held : p.Y * p.B * q.D = q.Y) (diff : Matrix U T ℝ) :
    (∃! W : Matrix T I ℝ, W * p.D = p.Y) ∧
    p.weights = q.weights ∧ s.G.rank = 3 ∧
    (∀ Z : Matrix I (Fin 2) ℝ, Z * Zᵀ ≠ s.G) ∧
    (∀ r i j : I, ∑ k, (s.position a i k - s.position a r k) *
      (s.position a j k - s.position a r k) =
        s.G i j - s.G i r - s.G r j + s.G r r) ∧
    ∃ R : Frame, R * Rᵀ = 1 ∧ s.position a * R = s.position b ∧
      p.view s a * R = q.view s b ∧
      q.rate s b diff = (p.tick / q.tick) • (p.rate s a diff * R) := by
  have same : p.weights = q.weights := by
    unfold Panel.weights
    rw [← held, Matrix.mul_assoc, q.resolves, Matrix.mul_one]
  obtain ⟨ortho, sites⟩ := s.frame a b
  let R := a.B * b.A
  have pos : p.view s a * R = q.view s b := by
    unfold Panel.view R
    rw [Matrix.mul_assoc, sites, same]
  refine ⟨p.only_reading, same, s.rank_three a, s.no_plane a,
    s.inside a, R, ortho, sites, pos, ?_⟩
  unfold Panel.rate
  rw [Matrix.smul_mul, Matrix.mul_assoc, pos, smul_smul,
    div_eq_mul_inv, mul_right_comm, mul_inv_cancel₀ p.positive.ne', one_mul]

assert_no_sorry anchors
assert_no_sorry Survey.coefficients
assert_no_sorry Survey.gram
assert_no_sorry reconstruct

/-- The observed G,A,B,J anchor block needs no unmeasured three-vector.
c is the positive contrast calibrated by the trit test. -/
theorem guide_anchors (c : ℝ) (hs : c^2 = 1/5) :
    Nonempty (Axes !![1,1+c,1+c; 1+c,2+2*c,1+c; 1+c,1+c,2+2*c]) := by
  have r : 2+2*c-( (1+c) / √(1:ℝ) )^2 = 4/5 := by
    rw [Real.sqrt_one, div_one]
    nlinarith
  apply anchors
  · norm_num
  · rw [r]
    norm_num
  · rw [r, div_pow, Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 4/5)]
    rw [Real.sqrt_one, div_one]
    have s : 1+c-(1+c)*(1+c) = -c-1/5 := by nlinarith
    rw [s]
    have h : c < 1/2 := by nlinarith
    nlinarith

/-- An even and an oriented normal surface channel retain the two
directions of a mode. For the wave comparison q is i times the
nonzero normal momentum. The index carries two tangential wave
numbers and the frequency on the observer's clock. -/
def fold {L F : Type} [Field F] (q : L → F)
    (z : L → F × F) (l : L) : F × F :=
  (((z l).1 + (z l).2) / 2, ((z l).2 - (z l).1) / (2 * q l))

def unfoldModes {L F : Type} [Field F] (q : L → F)
    (y : L → F × F) (l : L) : F × F :=
  ((y l).1 - q l * (y l).2, (y l).1 + q l * (y l).2)

theorem surface_equivalence {L F : Type} [Field F] [CharZero F]
    (q : L → F) (h : ∀ l, q l ≠ 0) :
    Function.LeftInverse (unfoldModes q) (fold q) ∧
    Function.RightInverse (unfoldModes q) (fold q) := by
  constructor <;> intro x <;> funext l <;> have hl := h l <;>
    apply Prod.ext <;> simp only [fold, unfoldModes] <;> field_simp <;> ring

/-- The even signal alone always admits two distinct signed profiles. -/
theorem missing_normal {F : Type} [Field F] (a b : F) :
    (a+1,b-1) ≠ (a,b) ∧ (a+1+(b-1))/2 = (a+b)/2 := by
  constructor
  · intro h
    have e : a+1 = a := congrArg Prod.fst h
    exact one_ne_zero (add_left_cancel (e.trans (add_zero a).symm))
  · ring

/-- The combined finite implication for the sampled guide. The hypotheses
are tests on the Gram readings, the two response tables and the contrast.
No chosen axes or input world lines occur in these hypotheses. -/
theorem local_holography {U : Type} [Fintype T] (s : Survey I)
    (c : ℝ) (hs : c^2 = 1/5)
    (block : s.block = !![1,1+c,1+c; 1+c,2+2*c,1+c; 1+c,1+c,2+2*c])
    (p : Panel T I J) (q : Panel T I L)
    (held : p.Y * p.B * q.D = q.Y) (diff : Matrix U T ℝ) :
    ∃ a : Axes s.block,
      (∃! W : Matrix T I ℝ, W * p.D = p.Y ∧ W * q.D = q.Y) ∧
      s.G.rank = 3 ∧
      (∀ Z : Matrix I (Fin 2) ℝ, Z * Zᵀ ≠ s.G) ∧
      (∀ r i j : I, ∑ k, (s.position a i k - s.position a r k) *
        (s.position a j k - s.position a r k) =
          s.G i j - s.G i r - s.G r j + s.G r r) ∧
      ∀ b : Axes s.block, ∃ R : Frame, R * Rᵀ = 1 ∧
        s.position a * R = s.position b ∧
        p.view s a * R = q.view s b ∧
        q.rate s b diff = (p.tick / q.tick) • (p.rate s a diff * R) := by
  have has : Nonempty (Axes s.block) := by
    rw [block]
    exact guide_anchors c hs
  obtain ⟨a⟩ := has
  refine ⟨a, ?_, s.rank_three a, s.no_plane a, s.inside a, ?_⟩
  · refine ⟨p.weights, ⟨p.fits, held⟩, ?_⟩
    intro W hw
    exact p.only_reading.unique hw.1 p.fits
  · intro b
    exact (reconstruct s a b p q held diff).2.2.2.2.2

assert_no_sorry local_holography
#print axioms local_holography

assert_no_sorry guide_anchors
assert_no_sorry surface_equivalence
assert_no_sorry missing_normal
#print axioms reconstruct
#print axioms guide_anchors
#print axioms surface_equivalence

end OPH.EinsteinBranch.SurfaceHistory
