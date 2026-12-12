import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Util.AssertNoSorry

/-! Finite scalar part of the SU(3) crossing estimate. The decomposition of
the measured effect and the representation of the inside are separate
hypotheses. The rational constants round both log dimensions down. -/

namespace ColourCrossing

noncomputable def a : ℝ := 1098612/1000000
noncomputable def b : ℝ := 2079441/1000000
noncomputable def l : ℝ := 1283/1000
noncomputable def h (e : ℝ) : ℝ := b-a+l*(1-e)

/-- u and v are the colour and remaining weights of the singlet projection.
The contractions are the partial traces of the four eigenspace projectors. -/
theorem compression {u v : ℝ} (hu : 0 ≤ u) (hv : 0 ≤ v) :
    b^2/h 1*(u/9) + b^2/h (-1/20)*(5*u/9) +
    b^2/h (-1/4)*(3*u/9) + b^2/h 0*v ≤ b*(u+v) := by
  unfold h b a l
  linarith only [hu,hv]

/-- For eigenvalue e, the residual is
h(e) times the squared norm of the projected x - b/h(e) Qx. -/
noncomputable def residual (e x g r : ℝ) : ℝ := h e*x + b^2/h e*g - 2*b*r

/-- The four c values are real parts of projected inner products with
the singlet component. Their sum equals its squared norm. -/
theorem conjugate {x y z w u v c₁ c₂ c₃ c₄ : ℝ}
    (hu : 0 ≤ u) (hv : 0 ≤ v) (sum : c₁+c₂+c₃+c₄ = u+v)
    (p : 0 ≤ residual 1 x (u/9) c₁)
    (s : 0 ≤ residual (-1/20) y (5*u/9) c₂)
    (t : 0 ≤ residual (-1/4) z (3*u/9) c₃)
    (n : 0 ≤ residual 0 w v c₄) :
    a*(x+y+z+w)-l*((x+y+z+w)-(x-y/20-z/4)) ≤ b*((x+y+z+w)-(u+v)) := by
  have bound := compression hu hv
  unfold residual at p s t n
  unfold h at p s t n bound
  linarith only [bound,p,s,t,n,congrArg (fun j : ℝ => b*j) sum]

theorem other {mass k value : ℝ} (top : k ≤ mass) (cost : a*mass ≤ value) :
    a*mass-l*(mass-k) ≤ value := by
  unfold l
  linarith only [cost,top]

theorem noColour {mass : ℝ} (pos : 0 ≤ mass) : a*mass-l*(mass-0) ≤ 0 := by
  unfold a l
  linarith only [pos]

theorem archived {k value : ℝ} (data : 540161167/1000000000 ≤ k)
    (witness : a-l*(1-k) ≤ value) :
    508638/1000000 < value ∧ 16309682414/10000000000/4 < value := by
  unfold a l at witness
  constructor <;> linarith only [data,witness]

assert_no_sorry compression
assert_no_sorry conjugate
assert_no_sorry other
assert_no_sorry noColour
assert_no_sorry archived
end ColourCrossing
