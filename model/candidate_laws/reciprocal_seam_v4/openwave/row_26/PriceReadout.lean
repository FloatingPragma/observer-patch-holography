import Mathlib.Tactic.Linarith
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Util.AssertNoSorry

/-! Three neutral homes in cyclic order (0,1,2). The Hermitian excess K has
diagonal a,b,c and entries x+iu, y+iv, z+iw on 01,12,20. Its uniform vector
is null. The +i setting is (|0⟩+i|1⟩)/√2. All costs here are contrasts in
one common normalization. These scalar statements assume the null vector
and the indicated readings, with no conversion to a physical duration. -/
namespace ReciprocalSeam.PriceReadout

/-- The real and imaginary row sums, plus the measured quadrature p,
determine every entry. The conjugate setting gives a held prediction. -/
theorem recover (a b c x y z u v w p : ℝ)
    (r₀ : a + x + z = 0) (r₁ : b + x + y = 0) (r₂ : c + y + z = 0)
    (i₀ : u - w = 0) (i₁ : v - u = 0)
    (plus : 2 * p = a + b - 2 * u) :
    x = (c-a-b)/2 ∧ y = (a-b-c)/2 ∧ z = (b-c-a)/2 ∧
    u = (a+b)/2-p ∧ v = u ∧ w = u ∧ (a+b)/2+u = a+b-p := by
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_, ?_⟩ <;> linarith

/-- A shift by dI in the unsubtracted cost is invisible on all
unit-trace inputs compared with the intact reading. -/
theorem shift (a b c joint base d p q r : ℝ) (norm : p+q+r=1) :
    (a+d)*p+(b+d)*q+(c+d)*r+joint-(base+d) =
      a*p+b*q+c*r+joint-base := by
  linarith [congrArg (fun x : ℝ => d*x) norm]

/-- Bound a single pair's contribution. The 2 by 2 principal minor of the
input gives r²+s² ≤ p q for its entry r+is in the reverse direction. -/
private theorem pair (e x h p q r s : ℝ) (he : 0 ≤ e)
    (hx : |x| ≤ 3*e/2) (hh : |h| ≤ 2*e) (hp : 0 ≤ p) (hq : 0 ≤ q)
    (minor : r^2 + s^2 ≤ p*q) :
    |2*(x*r-h*s)| ≤ 5*e*(p+q)/2 := by
  have bound : 3*|r|+4*|s| ≤ 5*(p+q)/2 := by
    by_contra! bad
    have pos := mul_pos (sub_pos.mpr bad)
      (by linarith : 0 < 3*|r|+4*|s| + 5*(p+q)/2)
    linarith only [pos, sq_nonneg (4*|r|-3*|s|), sq_abs r, sq_abs s, minor,
      sq_nonneg (p-q)]
  have a := mul_le_mul_of_nonneg_right hx (abs_nonneg r)
  have b := mul_le_mul_of_nonneg_right hh (abs_nonneg s)
  rw [← abs_mul] at a b
  have ⟨al,au⟩ := abs_le.mp a
  have ⟨bl,bu⟩ := abs_le.mp b
  apply abs_le.mpr
  constructor <;> linarith [mul_le_mul_of_nonneg_left bound he]

/-- a,b,c,t are the four signed reading errors. This is the error in the
imaginary part and in the predicted mean on any positive unit-trace
three-home input, including coherent superpositions. -/
theorem error (e a b c t p q r x y z u v w : ℝ)
    (he : 0 ≤ e) (ha : |a| ≤ e) (hb : |b| ≤ e) (hc : |c| ≤ e) (ht : |t| ≤ e)
    (hp : 0 ≤ p) (hq : 0 ≤ q) (hr : 0 ≤ r) (norm : p+q+r=1)
    (m₀ : x^2 + u^2 ≤ p*q) (m₁ : y^2 + v^2 ≤ q*r) (m₂ : z^2 + w^2 ≤ r*p) :
    let h := (a+b)/2-t
    |h| ≤ 2*e ∧
    |a*p+b*q+c*r + 2*((c-a-b)/2*x-h*u) + 2*((a-b-c)/2*y-h*v) +
      2*((b-c-a)/2*z-h*w)| ≤ 6*e := by
  have diag (d m : ℝ) (hd : |d| ≤ e) (hm : 0 ≤ m) : |d*m| ≤ e*m := by
    rw [abs_mul, abs_of_nonneg hm]
    exact mul_le_mul_of_nonneg_right hd hm
  have ⟨al,au⟩ := abs_le.mp (diag a p ha hp)
  have ⟨bl,bu⟩ := abs_le.mp (diag b q hb hq)
  have ⟨cl,cu⟩ := abs_le.mp (diag c r hc hr)
  have ⟨aa,ab⟩ := abs_le.mp ha
  have ⟨ba,bb⟩ := abs_le.mp hb
  have ⟨ca,cb⟩ := abs_le.mp hc
  have ⟨ta,tb⟩ := abs_le.mp ht
  have hh : |(a+b)/2-t| ≤ 2*e := abs_le.mpr (by constructor <;> linarith)
  have ⟨xl,xu⟩ := abs_le.mp (pair e ((c-a-b)/2) _ p q x u he
    (abs_le.mpr (by constructor <;> linarith)) hh hp hq m₀)
  have ⟨yl,yu⟩ := abs_le.mp (pair e ((a-b-c)/2) _ q r y v he
    (abs_le.mpr (by constructor <;> linarith)) hh hq hr m₁)
  have ⟨zl,zu⟩ := abs_le.mp (pair e ((b-c-a)/2) _ r p z w he
    (abs_le.mpr (by constructor <;> linarith)) hh hr hp m₂)
  refine ⟨hh, abs_le.mpr ?_⟩
  have sum : e*(p+q+r)=e := by rw [norm, mul_one]
  constructor <;> linarith only [al,au,bl,bu,cl,cu,xl,xu,yl,yu,zl,zu,sum]

assert_no_sorry recover
assert_no_sorry shift
assert_no_sorry error
end ReciprocalSeam.PriceReadout
