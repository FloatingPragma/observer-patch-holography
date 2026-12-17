import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Pointwise metric uniqueness from four tangent planes.
    The ten readings below are evaluations of the residual quadratic
    in the common coordinates (s,z,x,y). Mixed coefficients include
    the factor of two from the corresponding symmetric matrix. -/
namespace V5Common.Four

structure Quad where
  ss : ℝ
  sz : ℝ
  zz : ℝ
  sx : ℝ
  zx : ℝ
  sy : ℝ
  zy : ℝ
  xx : ℝ
  xy : ℝ
  yy : ℝ

noncomputable section

def Quad.eval (Q : Quad) (s z x y : ℝ) : ℝ :=
  Q.ss*s^2 + Q.sz*s*z + Q.zz*z^2 + (Q.sx*s+Q.zx*z)*x +
  (Q.sy*s+Q.zy*z)*y + Q.xx*x^2 + Q.xy*x*y + Q.yy*y^2

def zero : Quad := ⟨0,0,0,0,0,0,0,0,0,0⟩

/-- Exactly ten scalar comparisons suffice. No restriction on the three
    transverse offsets, including vanishing or coincident offsets. -/
theorem ten (Q : Quad) {a b k l m : ℝ}
    (ha : 0 < a) (hp : b ≠ a) (hn : b ≠ -a)
    (xx : Q.eval 0 0 1 0 = 0) (yy : Q.eval 0 0 0 1 = 0)
    (xy : Q.eval 0 0 1 (-1) = 0)
    (A : Q.eval a 1 k k = 0)
    (X : Q.eval a 1 (k+1) k = 0)
    (Y : Q.eval a 1 k (k+1) = 0)
    (N : Q.eval (-a) 1 0 l = 0)
    (Z : Q.eval (-a) 1 1 (l-1) = 0)
    (B : Q.eval b 1 m 0 = 0)
    (D : Q.eval b 1 m 1 = 0) :
    Q = zero := by
  -- The three z = 0 comparisons kill the purely transverse block.
  simp [Quad.eval] at xx yy
  simp [Quad.eval, xx, yy] at xy
  simp only [Quad.eval, xx, yy, xy] at A X Y N Z B D
  -- The second slope fixes the y term. The opposed plane fixes x.
  have sy : Q.sy = 0 := by
    apply mul_left_cancel₀ (sub_ne_zero.mpr hp)
    linear_combination D - B - Y + A
  have zy : Q.zy = 0 := by
    linear_combination Y - A - a * sy
  simp only [sy, zy] at A X N Z B
  have sx : Q.sx = 0 := by
    apply mul_left_cancel₀ (show 2*a ≠ 0 by linarith)
    linear_combination X - A - Z + N
  have zx : Q.zx = 0 := by
    linear_combination X - A - a * sx
  -- Three distinct slopes remain for the binary quadratic in (s,z).
  simp only [sx, zx] at A N B
  have sz : Q.sz = 0 := by
    apply mul_left_cancel₀ (show 2*a ≠ 0 by linarith)
    linear_combination A - N
  have ss : Q.ss = 0 := by
    have nb : b + a ≠ 0 := by
      intro h
      apply hn
      linarith
    apply mul_left_cancel₀ (mul_ne_zero (sub_ne_zero.mpr hp) nb)
    linear_combination B - A - (b-a) * sz
  have zz : Q.zz = 0 := by
    linear_combination A - a^2 * ss - a * sz
  obtain ⟨_,_,_,_,_,_,_,_,_,_⟩ := Q
  simp_all [zero]

/-- The four planes are specified by intrinsic norm agreement only.
    Each free argument ranges over the two coordinates on its own plane. -/
theorem four_planes (Q : Quad) {a b k l m : ℝ}
    (ha : 0 < a) (hp : b ≠ a) (hn : b ≠ -a)
    (P : ∀ z y, Q.eval (a*z) z (k*z) y = 0)
    (R : ∀ z x, Q.eval (a*z) z x (k*z) = 0)
    (S : ∀ z x, Q.eval (-a*z) z x (l*z-x) = 0)
    (T : ∀ z y, Q.eval (b*z) z (m*z) y = 0) :
    Q = zero := by
  apply ten Q (k := k) (l := l) (m := m) ha hp hn
  · simpa using R 0 1
  · simpa using P 0 1
  · simpa using S 0 1
  · simpa using P 1 k
  · simpa using R 1 (k+1)
  · simpa using P 1 (k+1)
  · simpa using S 1 0
  · simpa using S 1 1
  · simpa using T 1 0
  · simpa using T 1 1

assert_no_sorry ten
assert_no_sorry four_planes
#print axioms four_planes

end
end V5Common.Four
