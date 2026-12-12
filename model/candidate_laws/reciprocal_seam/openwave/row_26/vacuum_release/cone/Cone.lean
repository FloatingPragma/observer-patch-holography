import Mathlib.Tactic
import Mathlib.Util.AssertNoSorry

/-!
Six equally weighted directions, and radial projection of a smooth
cone correction after the Taylor expansion in the accompanying note.
-/

namespace OPH.ReciprocalSeam.Cone

noncomputable def six (s : ℝ) (f : ℝ → ℝ → ℝ) :=
  f (s/2) (1/2) + f 0 1 + f (-s/2) (1/2) +
  f (-s/2) (-1/2) + f 0 (-1) + f (s/2) (-1/2)

/-- A uniform or quadratic response averages to zero in the radial signal. -/
theorem even_cancels (s a b c d : ℝ) :
    six s (fun x y => y*(a + b*x^2 + c*x*y + d*y^2)) = 0 := by
  unfold six
  ring

/-- The one-hop phase work of a transparent packet. -/
theorem mobility :
    six (Real.sqrt 3) (fun x _ => x^2)/18 = 1/6 := by
  unfold six
  have h : Real.sqrt 3 ^ 2 = 3 := Real.sq_sqrt (by norm_num)
  linear_combination h/18

/-- Contraction of the signed first and second moments with T_ijk,
    symmetric in j,k. Labels a,b,c,d,e,f are xxx,xxy,xyy,yxx,yxy,yyy. -/
theorem third_moment (a b c d e f : ℝ) :
    six (Real.sqrt 3) (fun x y => y * (
      a*x^3 + (2*b+d)*x^2*y + (c+2*e)*x*y^2 + f*y^3 +
      ((a+c)*x + (d+f)*y)/2)) =
    9/4*(d+f) + 3/2*(b+f) := by
  unfold six
  have h : Real.sqrt 3 ^ 2 = 3 := Real.sq_sqrt (by norm_num)
  linear_combination ((2*b+d)/4)*h

/-- z = cosh(t/2), w = cosh(t). g measures the inverse transform,
    b the undisturbed overlap and c the squared-charge action factor. -/
theorem radial_image {R z : ℝ} (hr : 0 < R) (hz : 0 < z) (g b c w : ℝ) :
    R^2 * (c*b/12) *
      (9/4*(g/(4*R^2*z)) + 3/2*(g*w/(4*R^2*z))) =
    c*b*g*(9+6*w)/(192*z) := by
  field_simp
  ring

theorem positive_image {z g b c w : ℝ} (hz : 0 < z) (hg : 0 < g)
    (hb : 0 < b) (hc : 0 < c) (hw : 0 < w) :
    0 < c*b*g*(9+6*w)/(192*z) := by positivity

assert_no_sorry even_cancels
assert_no_sorry mobility
assert_no_sorry third_moment
assert_no_sorry radial_image
assert_no_sorry positive_image

end OPH.ReciprocalSeam.Cone
