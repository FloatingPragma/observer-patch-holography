import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Local departure reading, complementary capacity and a fixed-volume
    comparison at a finite diameter. All physical calibrations are hypotheses. -/
namespace V5Common.Prefix

noncomputable section

/-- A right departure makes one record. It returns to the source with
    probability (v-1)/v. The other departure returns with probability (u-1)/u. -/
theorem returns {u v n : ℝ} (hu : 0 < u) (hv : 0 < v)
    (first : n = (1+(v-1)/v*n)/2 + (u-1)/u*n/2) :
    n = u*v/(u+v) := by
  field_simp at first
  apply (eq_div_iff (by positivity)).2
  linarith

theorem kernel {u v : ℝ} (hu : 0 < u) (hv : 0 < v) :
    u*v/(u+v) = (((u+v)/2)^2-((u-v)/2)^2)/(2*((u+v)/2)) := by
  field_simp
  ring

def term (x : ℝ) : ℝ := -(x*Real.log x)

def inside (l r x : ℝ) := term x + term (1-x) + ((1-x)*l+x*r)*Real.log 2
def outside (l r m x : ℝ) := ((1-x)*(m-l)+x*(m-r))*Real.log 2

theorem sum_formula (l r m x : ℝ) :
    inside l r x + outside l r m x = term x + term (1-x) + m*Real.log 2 := by
  unfold inside outside
  ring

theorem inside_slope (l r : ℝ) :
    HasDerivAt (inside l r) ((r-l)*Real.log 2) (1/2) := by
  have i := hasDerivAt_id' (1/2:ℝ)
  have j := (hasDerivAt_const (1/2:ℝ) (1:ℝ)).sub i
  have h := ((i.mul (i.log (by norm_num))).neg.add
    (j.mul (j.log (by norm_num))).neg).add
    (((j.mul_const l).add (i.mul_const r)).mul_const (Real.log 2))
  convert h using 1
  simp only [Pi.sub_apply]
  rw [show (1:ℝ) - 1/2 = 1/2 by norm_num]
  ring

theorem outside_slope (l r m : ℝ) :
    HasDerivAt (outside l r m) (-((r-l)*Real.log 2)) (1/2) := by
  have i := hasDerivAt_id' (1/2:ℝ)
  have j := (hasDerivAt_const (1/2:ℝ) (1:ℝ)).sub i
  convert ((j.mul_const (m-l)).add (i.mul_const (m-r))).mul_const (Real.log 2) using 1
  ring

/-- If unresolved letters combine additively in the same surveyed area,
    measuring the unit response suffices. A change of the coverage rule is
    outside this premise. -/
theorem identical_channels {A : ℕ → ℝ} (add : ∀ n, A (n+1) - A n = A 1 - A 0)
    (n : ℕ) : A n = A 0 + n * (A 1 - A 0) := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [Nat.cast_succ]
    linarith [add n]

/-- Use the independent area per binary channel b and a pulse duration τ.
    The finite-radius identity δA|V = -∫w δG_nn is a geometric input.
    'stress' and 'geometry' are the corresponding weighted integrals.
    No assumption about a measurable final gravitational displacement. -/
theorem finite_constraint {l r b G d τ stress geometry area : ℝ}
    (time : 0 < τ)
    (unit : b = 4*G*Real.log 2)
    (speed : Real.pi^2*d = 2*Real.log 2*τ)
    (energy : stress = (r-l)*d*(Real.pi/4)/τ)
    (tiles : area = b*(l-r))
    (metric : area = -geometry) :
    geometry = 8*Real.pi*G*stress := by
  rw [unit] at tiles
  rw [show geometry = -(4*G*Real.log 2*(l-r)) by linarith, energy]
  calc
    _ = 4*G*Real.log 2*(r-l) := by ring
    _ = 2*G*(r-l)*(Real.pi^2*d)/τ := by rw [speed]; field_simp; ring
    _ = _ := by ring

/-- One isolated midpoint comparison determines one grid coefficient. -/
theorem isolate {G f t w : ℝ} (hw : 0 < w)
    (pair : w*f = 8*Real.pi*G*(w*t)) :
    f = 8*Real.pi*G*t := by
  apply mul_left_cancel₀ hw.ne'
  rw [pair]
  ring

assert_no_sorry returns
assert_no_sorry inside_slope
assert_no_sorry outside_slope
assert_no_sorry identical_channels
assert_no_sorry finite_constraint
#print axioms finite_constraint
end
end V5Common.Prefix
