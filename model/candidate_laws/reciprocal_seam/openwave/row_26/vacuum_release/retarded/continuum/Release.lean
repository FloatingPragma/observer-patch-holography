import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Util.AssertNoSorry

/-!
The finite angular contraction for a six-contact release. All coordinates
are dual face pitches in the regular triangular plane. The input moments
below are taken AFTER extracting the imaginary part and integrating.
The long-wave expansion, retardation, preparation, and the conversion
of the centroid into a physical acceleration are separate premises.
-/
namespace OPH.RetardedRelease
noncomputable section

/-- A regular hexagon at arbitrary orientation, t²=3. -/
def six (t x y : ℝ) (p : ℝ → ℝ → ℝ) :=
  p x y + p (-x) (-y) +
  p ((x-t*y)/2) ((t*x+y)/2) + p ((-x+t*y)/2) ((-t*x-y)/2) +
  p ((x+t*y)/2) ((-t*x+y)/2) + p ((-x-t*y)/2) ((t*x-y)/2)

/-- The linear source term times the first shift. The source-centre
offset contributes an arbitrary quadratic form in its direction. -/
def shifted (a b c d e f g : ℝ) (u v : ℝ) :=
  (a*u+b*v)*(c*u+d*v-(e*u^2+f*u*v+g*v^2))

theorem source_hexagon (t x y a b c d e f g : ℝ) (ht : t^2=3)
    (hn : x^2+y^2=1) :
    six t x y (shifted a b c d e f g) = 3*(a*c + b*d) := by
  calc
    _ = a*c*(3*x^2+t^2*y^2) + b*d*(3*y^2+t^2*x^2) +
        (a*d+b*c)*(3-t^2)*x*y := by unfold six shifted; ring
    _ = (3*(a*c+b*d))*(x^2+y^2) := by rw [ht]; ring
    _ = _ := by rw [hn,mul_one]

/-- For a probe corner w=(x,y), the adjacent directions are
(tx-y,ty+x)/2 and (tx+y,ty-x)/2. Their second moment is I/2+w wᵀ. -/
theorem probe_sides (t x y : ℝ) (ht : t^2=3) (hn : x^2+y^2=1) :
    ((t*x-y)/2)^2 + ((t*x+y)/2)^2 = 1/2 + x^2 ∧
    ((t*y+x)/2)^2 + ((t*y-x)/2)^2 = 1/2 + y^2 ∧
    ((t*x-y)/2)*((t*y+x)/2)+((t*x+y)/2)*((t*y-x)/2) = x*y := by
  have a : t^2*x^2=3*x^2 := by rw [ht]
  have b : t^2*y^2=3*y^2 := by rw [ht]
  have c : t^2*(x*y)=3*(x*y) := by rw [ht]
  constructor
  · linarith
  constructor <;> linarith

/-- The zeroth-order squared kernel is even under corner reversal.
Multiplying by either signed centroid coordinate kills its sum. -/
theorem no_monopole (t x y a b c d e : ℝ) :
    six t x y (fun u v => (a*u+b*v)*(c*u^2+d*u*v+e*v^2)) = 0 := by
  unfold six
  ring

theorem radial_moments (t x y : ℝ) (ht : t^2=3) (hn : x^2+y^2=1) :
    six t x y (fun u _ => u^2) = 3 ∧
    six t x y (fun u _ => u^4) = 9/4 ∧
    six t x y (fun u v => u^2*v^2) = 3/4 := by
  refine ⟨?_,?_,?_⟩
  · calc
      _ = 3*x^2+t^2*y^2 := by unfold six; ring
      _ = 3 := by rw [ht]; linarith
  · calc
      _ = (3*x^2+t^2*y^2)^2/4 := by unfold six; ring
      _ = (3*(x^2+y^2))^2/4 := by rw [ht]; ring
      _ = _ := by rw [hn]; ring
  · calc
      _ = ((9+(t^2)^2-4*t^2)*x^2*y^2+t^2*(x^4+y^4))/4 := by unfold six; ring
      _ = 3*(x^2+y^2)^2/4 := by rw [ht]; ring
      _ = _ := by rw [hn]; ring

theorem cross_moments (t x y : ℝ) (ht : t^2=3) :
    six t x y (fun u v => u*v) = 0 ∧
    six t x y (fun u v => u^3*v) = 0 ∧
    six t x y (fun u v => u*v^3) = 0 := by
  refine ⟨?_,?_,?_⟩
  · calc
      _ = (3-t^2)*x*y := by unfold six; ring
      _ = 0 := by rw [ht]; ring
  · calc
      _ = (3-t^2)*x*y*(3*x^2+t^2*y^2)/4 := by unfold six; ring
      _ = 0 := by rw [ht]; ring
  · calc
      _ = (3-t^2)*x*y*(3*y^2+t^2*x^2)/4 := by unfold six; ring
      _ = 0 := by rw [ht]; ring

/-- The three signed integrated moments are A=Im ∫f f',
B=Im ∫f(f-g)/r, C=Im ∫g(g'+(f-g)/r) for radial and tangential
entries f,g. The 3/2 accounts for the source hexagon and midpoint. -/
def tensor (A B C u v : ℝ) :=
  3/2*(A*(1/2+u^2)+B*(1/2+v^2)+C*v^2)

theorem angular (t x y A B C : ℝ) (ht : t^2=3) (hn : x^2+y^2=1) :
    six t x y (fun u v => u^2*tensor A B C u v) =
        3/2*(15*A/4 + 9*B/4 + 3*C/4) ∧
    six t x y (fun u v => u*v*tensor A B C u v) = 0 := by
  obtain ⟨a,b,c⟩ := radial_moments t x y ht hn
  obtain ⟨d,e,f⟩ := cross_moments t x y ht
  constructor
  · calc
      _ = 3/2*((A+B)/2*six t x y (fun u _ => u^2) +
        A*six t x y (fun u _ => u^4) +
        (B+C)*six t x y (fun u v => u^2*v^2)) := by unfold six tensor; ring
      _ = _ := by rw [a,b,c]; ring
  · calc
      _ = 3/2*((A+B)/2*six t x y (fun u v => u*v) +
        A*six t x y (fun u v => u^3*v) +
        (B+C)*six t x y (fun u v => u*v^3)) := by unfold six tensor; ring
      _ = _ := by rw [d,e,f]; ring

/-- Take L = π D²/(c R²) with the sign of the pole in the chosen
operator order. The indicated three moments hold for a smooth test
window constant one near the front. W is the product of the signed
visibility and the two squared writes. -/
theorem release (t x y A B C L W : ℝ) (ht : t^2=3) (hn : x^2+y^2=1)
    (a : A= -L/4) (b : B=L/2) (c : C=0) :
    W/36 * six t x y (fun u v => u^2*tensor A B C u v) = W*L/128 ∧
    W/36 * six t x y (fun u v => u*v*tensor A B C u v) = 0 := by
  obtain ⟨radial,transverse⟩ := angular t x y A B C ht hn
  rw [radial,transverse,a,b,c]
  constructor <;> ring

assert_no_sorry source_hexagon
assert_no_sorry probe_sides
assert_no_sorry no_monopole
assert_no_sorry radial_moments
assert_no_sorry cross_moments
assert_no_sorry angular
assert_no_sorry release
end
end OPH.RetardedRelease
