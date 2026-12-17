import Modular
import Tangent
import Mathlib.Analysis.SpecialFunctions.Log.Deriv

/-! A fixed choice between a local report and a fresh reference copy.
    The receiver sees only D, B or blank, including on every rejection. -/
namespace V5Common.Split

open OPH.EinsteinBranch V5Common.Modular
noncomputable section

def entropy (p : ℝ) := bulkEntropy (Sky.Tangent.data (fun _ => 1) (report p))
def action (k p : ℝ) := ∑ j, report p j * (2*k*active j)

theorem entropy_rate {p : ℝ → ℝ} {v : ℝ}
    (h : HasDerivAt p v 0) (ref : p 0 = 1/2) :
    HasDerivAt (fun t => entropy (p t)) (Real.log 2*v) 0 := by
  have form (x : ℝ) : entropy x = -(x*Real.log (x/2)) - (1-x)*Real.log (1-x) := by
    simp [entropy, bulkEntropy, shannonTerm, Sky.Tangent.data, report, Fin.sum_univ_succ]
    ring
  have a := (h.div_const 2).log (by change p 0/2 ≠ 0; rw [ref]; norm_num)
  have b := h.const_sub 1
  have d := (h.mul a).neg.sub (b.mul (b.log (by change 1-p 0 ≠ 0; rw [ref]; norm_num)))
  have gap0 := spectrum 0
  change -Real.log ((1:ℝ)/2/2) + Real.log (1-1/2) = Real.log 2 * 1 at gap0
  simp_rw [form]
  convert d using 1
  simp only [ref]
  linear_combination -v * gap0

variable {ι : Type} [Fintype ι]

def offered (w b x : ι → ℝ) : ℝ :=
  ∑ i, w i * (b i*x i + (1-b i)*(1/2))

/-- The fixed output length keeps the denominator equal to all opportunities. -/
theorem mixed (w b x : ι → ℝ) (mass : ∑ i, w i = 1) (j : Fin 3) :
    report (offered w b x) j =
      ∑ i, w i * (b i * report (x i) j + (1-b i) * report (1/2) j) := by
  have mix (a y : ℝ) : a * report y j + (1-a) * report (1/2) j =
      report (a*y + (1-a)*(1/2)) j := by
    fin_cases j <;> simp [report] <;> ring
  simp_rw [mix]
  fin_cases j
  · simp [report, offered, div_eq_mul_inv, Finset.sum_mul, mul_assoc]
  · simp [report, offered, div_eq_mul_inv, Finset.sum_mul, mul_assoc]
  · simp [report, offered, mul_sub, Finset.sum_sub_distrib, mass]

/-- Every cell has its own change of occupancy, with a common reference.
    Selection and the sampling weights are held fixed. -/
theorem weighted (w b : ι → ℝ) (mass : ∑ i, w i = 1) (k : ℝ)
    {p : ι → ℝ → ℝ} {v : ι → ℝ} (ref : ∀ i, p i 0 = 1/2)
    (dp : ∀ i, HasDerivAt (p i) (v i) 0) :
    HasDerivAt (fun t => entropy (offered w b (fun i => p i t)))
      (Real.log 2 * ∑ i, w i * (b i*v i)) 0 ∧
    HasDerivAt (fun t => action k (offered w b (fun i => p i t)))
      (step k * (Real.log 2 * ∑ i, w i * (b i*v i))) 0 := by
  have rate : HasDerivAt (fun t => offered w b (fun i => p i t))
      (∑ i, w i * (b i*v i)) 0 :=
    HasDerivAt.fun_sum fun i _ =>
      (((dp i).const_mul (b i)).add_const ((1-b i)*(1/2))).const_mul (w i)
  constructor
  · apply entropy_rate rate
    have keep (a : ℝ) : a*(1/2) + (1-a)*(1/2) = 1/2 := by ring
    simp only [offered, ref, keep, ← Finset.sum_mul, mass, one_mul]
  · have pay (x : ℝ) : action k x = 2*k*x := by
      simp [action, report, active, Fin.sum_univ_succ]
      ring
    simp_rw [pay]
    convert rate.const_mul (2*k) using 1
    have nz := (Real.log_pos (by norm_num : (1:ℝ) < 2)).ne'
    unfold step
    field_simp

def keep (rim cell : ℝ) : ℝ := (1-rim/cell)/(3/4)

/-- The clock ratios alone make this a legal retention at R=3/4.
    Matched rates on the round dictionary also imply these inequalities. -/
theorem clock {rim cell : ℝ} (pos : 0 < cell) (lo : cell ≤ 4*rim) (hi : rim ≤ cell) :
    0 ≤ keep rim cell ∧ keep rim cell ≤ 1 := by
  have lower : 1/4 ≤ rim/cell := (le_div_iff₀ pos).mpr (by linarith)
  have upper : rim/cell ≤ 1 := (div_le_iff₀ pos).mpr (by linarith)
  unfold keep
  constructor <;> linarith

/-- Equal sampling weights, equal and opposite transfers. Any statistic of
    the pooled incidence alone is constant on exactly this family. -/
theorem distinguish (a b : ℝ) (different : a ≠ b) (F : ℝ → ℝ) :
    HasDerivAt (fun t => entropy (offered (fun _ : Fin 2 => 1/2)
      ![a,b] ![1/2+t,1/2-t])) (Real.log 2*((a-b)/2)) 0 ∧
    Real.log 2*((a-b)/2) ≠ 0 ∧
    HasDerivAt (fun t => F (((1/2+t)+(1/2-t))/2)) 0 0 := by
  have flat (t : ℝ) : ((1/2+t)+(1/2-t))/2 = 1/2 := by ring
  have tilt (t : ℝ) :
      offered (fun _ : Fin 2 => 1/2) ![a,b] ![1/2+t,1/2-t] =
      1/2 + (a-b)/2*t := by
    simp [offered, Fin.sum_univ_succ]
    ring
  simp_rw [tilt, flat]
  refine ⟨entropy_rate ?_ (by simp), ?_, hasDerivAt_const _ _⟩
  · simpa using (((hasDerivAt_id' (0:ℝ)).const_mul ((a-b)/2)).const_add (1/2))
  · exact mul_ne_zero (Real.log_pos (by norm_num : (1:ℝ) < 2)).ne'
      (div_ne_zero (sub_ne_zero.mpr different) (by norm_num))

/-- The two aperture weights give independent measurements whenever
    both the rim rates and the source rates are distinct. Here h, j are
    reciprocal local rates and R, S are positive rim contrasts. -/
theorem independent {x y h j R S : ℝ} (r : R ≠ 0) (s : S ≠ 0)
    (rims : x ≠ y) (cells : h ≠ j) :
    ((1-x*h)/R)*((1-y*j)/S) - ((1-x*j)/R)*((1-y*h)/S) ≠ 0 := by
  have form : ((1-x*h)/R)*((1-y*j)/S) - ((1-x*j)/R)*((1-y*h)/S) =
      (x-y)*(j-h)/(R*S) := by field_simp; ring
  rw [form]
  exact div_ne_zero (mul_ne_zero (sub_ne_zero.mpr rims)
    (sub_ne_zero.mpr (Ne.symm cells))) (mul_ne_zero r s)

/-- A and B are independent geometric readings, in normalized units.
    They may be two area slopes, or one area slope and the exterior
    length test (c=d=1). The last two premises are the physical comparison. -/
theorem recover {a b c d A B m n p q : ℝ} (det : a*d-b*c ≠ 0)
    (geomA : A = a*m+b*n) (geomB : B = c*m+d*n)
    (readA : A = a*p+b*q) (readB : B = c*p+d*q) :
    m = p ∧ n = q := by
  have u : a*m+b*n = a*p+b*q := geomA.symm.trans readA
  have v : c*m+d*n = c*p+d*q := geomB.symm.trans readB
  constructor
  · apply sub_eq_zero.mp
    apply (mul_eq_zero.mp (show (a*d-b*c)*(m-p) = 0 by
      linear_combination d*u - b*v)).resolve_left det
  · apply sub_eq_zero.mp
    apply (mul_eq_zero.mp (show (a*d-b*c)*(n-q) = 0 by
      linear_combination a*v - c*u)).resolve_left det

/-- For weighted incidence p the energy slope is E under the stated
    exposure conversion. The conclusion is the integrated normal equation. -/
theorem normal {G a Δ k p E m : ℝ}
    (cal : G*Real.log 2 = 2*Real.pi*a^2)
    (proper : Δ = 2*Real.pi*a*step k)
    (time : Δ ≠ 0) (localAction : E*Δ = 2*k*p) (physical : m = p) :
    a*m = G*E := by
  have nz := (Real.log_pos (by norm_num : (1:ℝ) < 2)).ne'
  have unit : a*Δ = G*(2*k) := by
    rw [proper]
    unfold step
    field_simp
    linear_combination -k*cal
  apply mul_right_cancel₀ time
  rw [physical]
  linear_combination p*unit - G*localAction

assert_no_sorry independent
assert_no_sorry recover
assert_no_sorry normal
#print axioms independent
#print axioms recover
#print axioms normal
assert_no_sorry mixed
assert_no_sorry weighted
assert_no_sorry clock
assert_no_sorry distinguish
#print axioms weighted
#print axioms distinguish

end
end V5Common.Split
