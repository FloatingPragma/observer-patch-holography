import Mathlib.Analysis.Convex.Jensen
import Mathlib.Analysis.SpecialFunctions.Exp
import Mathlib.Tactic
import Mathlib.Util.AssertNoSorry

namespace OPH.EinsteinBranch.ExtendedSources

/-- Joined quiet readings two independently queried appointments apart.  The
shared bit is the material inventory, not the earlier detection result. -/
theorem quiet_pair (q a s : ℝ) :
    s * (1-q + q*(1-a)^2) + (1-s)*(1-q*a)^2 =
      (1-q*a)^2 + s*q*(1-q)*a^2 := by ring

/-- Reusing a binary inventory across two time blocks increases the no-receipt
probability. Each block still makes a new test of its emitter. -/
theorem merge_quiet {q x y : ℝ} (hq : 0 ≤ q) (hq' : q ≤ 1)
    (hx : x ≤ 1) (hy : y ≤ 1) :
    (1-q+q*x)*(1-q+q*y) ≤ 1-q+q*x*y := by
  have h := mul_nonneg (mul_nonneg hq (sub_nonneg.mpr hq'))
    (mul_nonneg (sub_nonneg.mpr hx) (sub_nonneg.mpr hy))
  nlinarith only [h]

/-- A strictly visible tagged slot identifies the persistence coefficient
in the population law from the excess of a second quiet measurement. -/
theorem retention_identified {q a s z : ℝ} (signal : q*(1-q)*a^2 ≠ 0)
    (read : z = (1-q*a)^2+s*q*(1-q)*a^2) :
    (z-(1-q*a)^2)/(q*(1-q)*a^2)=s := by
  rw [read, div_eq_iff signal]
  ring

/-- Each receiver averages a normalized visit kernel. Summing its concave
response gives at least the source responses weighted by their captured fractions. -/
theorem captured_response {I J : Type*} [Fintype I] [Fintype J]
    (K : I → J → ℝ) (v : J → ℝ) (f : ℝ → ℝ)
    (conc : ConcaveOn ℝ Set.univ f) (pos : ∀ i j, 0 ≤ K i j)
    (norm : ∀ i, ∑ j, K i j = 1) :
    (∑ j, (∑ i, K i j)*f (v j)) ≤ ∑ i, f (∑ j, K i j*v j) := by
  calc
    (∑ j, (∑ i, K i j)*f (v j))
        = ∑ i, ∑ j, K i j*f (v j) := by
            simp_rw [Finset.sum_mul]
            rw [Finset.sum_comm]
    _ ≤ _ := Finset.sum_le_sum fun i _ => by
      simpa only [smul_eq_mul] using conc.le_map_sum
        (t := Finset.univ) (w := K i) (p := v)
        (fun j _ => pos i j) (norm i) (fun _ _ => Set.mem_univ _)

/-- Rotating both the sources and the receiver leaves the exposure kernel
unchanged. Relabelling the sum transports the source distribution. -/
theorem rotated_exposure {I J : Type*} [Fintype J] (K : I → J → ℝ)
    (r : I ≃ I) (s : J ≃ J) (u : J → ℝ)
    (equivariant : ∀ i j, K (r i) (s j) = K i j) (i : I) :
    ∑ j, K (r i) j * u j = ∑ j, K i j * u (s j) := by
  calc
    ∑ j, K (r i) j * u j = ∑ j, K (r i) (s j) * u (s j) :=
      (s.sum_comp (fun j => K (r i) j * u j)).symm
    _ = ∑ j, K i j * u (s j) := by simp_rw [equivariant]

/-- A mass-preserving average over equivalent receiver directions increases
the integrated concave response on a complete aperture. -/
theorem angular_average_upper {I : Type*} [Fintype I] (K : I → I → ℝ)
    (z : I → ℝ) (f : ℝ → ℝ) (conc : ConcaveOn ℝ Set.univ f)
    (pos : ∀ i j, 0 ≤ K i j) (rows : ∀ i, ∑ j, K i j = 1)
    (cols : ∀ j, ∑ i, K i j = 1) :
    ∑ j, f (z j) ≤ ∑ i, f (∑ j, K i j * z j) := by
  simpa only [cols, one_mul] using captured_response K z f conc pos rows

/-- Tangent support for the exponential, written at the observed second-to-first
moment. Integrating this inequality over the receiver clock gives the paper's
bound on mean stored energy. -/
theorem exponential_tangent (s x c : ℝ) :
    Real.exp (-s*c)*(1+s*(c-x)) ≤ Real.exp (-s*x) := by
  have h := mul_le_mul_of_nonneg_left (Real.add_one_le_exp (s*(c-x)))
    (Real.exp_nonneg (-s*c))
  rw [← Real.exp_add] at h
  convert h using 1 <;> congr 1 <;> ring

/-- Integrand of the first/second-moment bound. The first moment is bounded
below and the second above; exact weights or normalization of cell volumes
are unnecessary. -/
theorem two_moment_integrand {I : Type*} [Fintype I] (w x : I → ℝ)
    (hw : ∀ i, 0 ≤ w i) (hx : ∀ i, 0 ≤ x i) {s c M : ℝ} (hs : 0 ≤ s)
    (hM : M ≤ ∑ i, w i*x i)
    (hI : (∑ i, w i*(x i)^2) ≤ c*(∑ i, w i*x i)) :
    M*Real.exp (-s*c) ≤ ∑ i, w i*x i*Real.exp (-s*x i) := by
  have spread := sub_nonneg.mpr hI
  have hp := Real.exp_nonneg (-s*c)
  calc
    M*Real.exp (-s*c)
        ≤ (∑ i, w i*x i)*Real.exp (-s*c) := mul_le_mul_of_nonneg_right hM hp
    _ ≤ ((∑ i, w i*x i) + s*(c*(∑ i, w i*x i) - ∑ i, w i*(x i)^2))*
          Real.exp (-s*c) := by
        exact mul_le_mul_of_nonneg_right (le_add_of_nonneg_right (mul_nonneg hs spread)) hp
    _ = (∑ i, (w i*x i + s*(c*(w i*x i) - w i*(x i)^2)))*Real.exp (-s*c) := by
        rw [Finset.sum_add_distrib, ← Finset.mul_sum, Finset.sum_sub_distrib,
          ← Finset.mul_sum]
    _ = ∑ i, w i*x i*(Real.exp (-s*c)*(1+s*(c-x i))) := by
        rw [Finset.sum_mul]
        exact Finset.sum_congr rfl fun i _ => by ring
    _ ≤ _ := Finset.sum_le_sum fun i _ =>
      mul_le_mul_of_nonneg_left (exponential_tangent s (x i) c) (mul_nonneg (hw i) (hx i))

/-- Increment of the summed exposure from initial Poisson stock and independent
replacements, with u the single-emitter probability of disappearance or contact. -/
theorem renewal_increment (a s u : ℝ) (hu : u ≠ 0) (t : ℕ) :
    (a*(1-s)/u*((t:ℝ)+1) + s*a^2/u^2*(1-(1-u)^(t+1))) -
    (a*(1-s)/u*(t:ℝ) + s*a^2/u^2*(1-(1-u)^t)) =
    a*(1-s)/u + s*a^2/u*(1-u)^t := by
  rw [pow_succ]
  field_simp
  ring

assert_no_sorry quiet_pair
assert_no_sorry merge_quiet
assert_no_sorry retention_identified
assert_no_sorry captured_response
assert_no_sorry rotated_exposure
assert_no_sorry angular_average_upper
assert_no_sorry exponential_tangent
assert_no_sorry two_moment_integrand
assert_no_sorry renewal_increment
#print axioms quiet_pair
#print axioms merge_quiet
#print axioms retention_identified
#print axioms captured_response
#print axioms rotated_exposure
#print axioms angular_average_upper
#print axioms exponential_tangent
#print axioms two_moment_integrand
#print axioms renewal_increment

end OPH.EinsteinBranch.ExtendedSources

