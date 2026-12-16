import Mathlib.Analysis.Calculus.Deriv.MeanValue
import Mathlib.Analysis.Calculus.Deriv.Mul
import Mathlib.Analysis.Calculus.TangentCone.Real
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Rigidity on a continuous stationary shell. Integrals are differences of
primitives. The physical clock, angle and volume identifications, weight signs,
and the local entropy bounds are inputs. See one_path.md. -/
namespace ReciprocalSeam.OnePath
open Set

variable {u v c : ℝ} {f a : ℝ → ℝ}

/-- On the restricted two-coefficient metric, pass directly from
the launch and incidence tests to the proper-clock release response.
The squared lapse variation is e, its radius derivative ep, and the
inverse radial coefficient variation is f. T is fixed independently. -/
theorem bearings {r h A B T p z a₁ a₂ M e ep f acceleration : ℝ}
    (hr : 0 < r) (hh : 0 < h) (ha : 0 < a₂)
    (launch : p = -(a₁*A + a₂*B)) (incidence : 5*z = 8*A)
    (testP : p = -(a₁+a₂)*T) (testZ : 5*z = 8*T)
    (profile : M = B+(A-B)*r^2)
    (space : r*f = -2*M) (lapse : r*e = -2*A) (gradient : r^2*ep = 2*A)
    (geodesic : 2*h*acceleration = 2*r*f-h*ep-2*r*e) :
    A = T ∧ B = T ∧ acceleration = -T/r^2 := by
  have atgt : A = T := by linarith only [incidence, testZ]
  have btgt : B = T := by
    apply mul_left_cancel₀ ha.ne'
    rw [atgt] at launch
    linarith only [launch, testP]
  have mtgt : M = T := by rw [profile, atgt, btgt]; ring
  have same : r*f = r*e := by rw [space, lapse, mtgt, atgt]
  have opposite : 2*acceleration = -ep := by
    apply mul_left_cancel₀ hh.ne'
    linarith only [same, geodesic]
  refine ⟨atgt, btgt, ?_⟩
  rw [eq_div_iff (pow_ne_zero 2 hr.ne')]
  rw [atgt] at gradient
  linarith only [gradient, congrArg (fun x => r^2*x) opposite]

/-- Positive weight below its zero, negative above it. -/
structure Contrast (u v c : ℝ) (a : ℝ → ℝ) : Prop where
  cut : c ∈ Icc u v
  inner : ∀ x ∈ Icc u v, x < c → 0 < a x
  outer : ∀ x ∈ Icc u v, c < x → a x < 0

private theorem vanishingDerivative (uv : u < v) (x : ℝ) (hx : x ∈ Icc u v)
    {d : ℝ} (df : HasDerivAt f d x) (fixed : ∀ z ∈ Icc u v, f z = f c) : d = 0 := by
  have flat : HasDerivWithinAt f 0 (Icc u v) x :=
    (hasDerivWithinAt_const x (Icc u v) (f c)).congr_of_mem fixed hx
  exact UniqueDiffWithinAt.eq_deriv _ (uniqueDiffOn_Icc uv x hx) df.hasDerivWithinAt flat

/-- A signed average of a rising profile is nonpositive, strictly so
unless the profile is constant. F integrates a f. G integrates a. -/
theorem ordered {F G : ℝ → ℝ} (uv : u < v) (w : Contrast u v c a)
    (fm : MonotoneOn f (Icc u v))
    (df : ∀ x ∈ Icc u v, HasDerivAt F (a x * f x) x)
    (dg : ∀ x ∈ Icc u v, HasDerivAt G (a x) x) (zero : G u = G v) :
    F v - F u ≤ 0 ∧ (0 ≤ F v - F u → ∀ x ∈ Icc u v, f x = f c) := by
  let K := fun x => F x - G x * f c
  let k := fun x => a x * (f x - f c)
  have calcK : ∀ x ∈ Icc u v, HasDerivAt K (k x) x := by
    intro x hx
    unfold k
    rw [mul_sub]
    exact (df x hx).sub ((dg x hx).mul_const (f c))
  have point (x : ℝ) (hx : x ∈ Icc u v) : k x ≤ 0 := by
    unfold k
    rcases lt_trichotomy x c with h | h | h
    · exact mul_nonpos_of_nonneg_of_nonpos (w.inner x hx h).le (sub_nonpos.mpr (fm hx w.cut h.le))
    · simp [h]
    · exact mul_nonpos_of_nonpos_of_nonneg (w.outer x hx h).le (sub_nonneg.mpr (fm w.cut hx h.le))
  have anti : AntitoneOn K (Icc u v) :=
    antitoneOn_of_hasDerivWithinAt_nonpos (convex_Icc u v)
      (HasDerivAt.continuousOn calcK) (f' := k)
      (fun x hx => (calcK x (interior_subset hx)).hasDerivWithinAt)
      (fun x hx => point x (interior_subset hx))
  have hu := left_mem_Icc.mpr uv.le
  have hv := right_mem_Icc.mpr uv.le
  have bound := anti hu hv uv.le
  unfold K at bound
  rw [zero] at bound
  refine ⟨by linarith, ?_⟩
  intro lower x hx
  have top : K u ≤ K v := by unfold K; rw [zero]; linarith
  have fixed : ∀ z ∈ Icc u v, K z = K u := fun z hz =>
    le_antisymm (anti hu hz hz.1) (top.trans (anti hz hv hz.2))
  have h := vanishingDerivative uv x hx (calcK x hx) fixed
  unfold k at h
  rcases lt_trichotomy x c with z | z | z
  · exact sub_eq_zero.mp ((mul_eq_zero.mp h).resolve_left (w.inner x hx z).ne')
  · rw [z]
  · exact sub_eq_zero.mp ((mul_eq_zero.mp h).resolve_left (w.outer x hx z).ne)

/-- At boost component √3 the two local sign inequalities suffice. -/
theorem auxiliary {m' y' g α : ℝ} (rest : 0 ≤ m')
    (boost : 0 ≤ 3*y' + g*m') (band : g ≤ 3*α) : 0 ≤ y' + α*m' := by
  linarith only [boost, mul_le_mul_of_nonneg_right band rest]

/-- A normalized positive shell mean of a constant profile recovers that
constant. The more general mean-value premise below only needs the profile
to meet its mean at some surveyed radius. -/
theorem release {R C S T e α : ℝ} {b m Q D F G H J : ℝ → ℝ}
    (uv : u < v) (ca : Contrast u v c a) (cb : Contrast u v e b)
    (mm : MonotoneOn m (Icc u v)) (qm : MonotoneOn Q (Icc u v))
    (df : ∀ x ∈ Icc u v, HasDerivAt F (a x * m x) x)
    (dg : ∀ x ∈ Icc u v, HasDerivAt G (a x) x) (zeroA : G u = G v)
    (dh : ∀ x ∈ Icc u v, HasDerivAt H (b x * Q x) x)
    (dj : ∀ x ∈ Icc u v, HasDerivAt J (b x) x) (zeroB : J u = J v)
    (mean : ∃ w ∈ Icc u v, m w = S)
    (optical : R = C*S + (F v - F u) + (H v - H u))
    (pos : 0 < C) (upper : S ≤ T) (lower : C*T ≤ R)
    (atRest : ∀ r ∈ Icc u v, ∃ i j g : ℝ,
      HasDerivAt m i r ∧ HasDerivAt Q j r ∧
      D r = m r + r^2*(1-r^2)*(j-(g+α)*i)) :
    S = T ∧ R = C*T ∧ ∀ r ∈ Icc u v, m r = T ∧ D r = T := by
  obtain ⟨le₁, sat₁⟩ := ordered uv ca mm df dg zeroA
  obtain ⟨le₂, sat₂⟩ := ordered uv cb qm dh dj zeroB
  have bound := mul_le_mul_of_nonneg_left upper pos.le
  have equal : C*T = C*S := by linarith
  have st : S = T := (mul_left_cancel₀ pos.ne' equal).symm
  have mf := sat₁ (by linarith)
  have qf := sat₂ (by linarith)
  obtain ⟨w, hw, hs⟩ := mean
  have strength := (mf w hw).symm.trans (hs.trans st)
  refine ⟨st, by linarith, ?_⟩
  intro r hr
  obtain ⟨i, j, g, mi, qj, law⟩ := atRest r hr
  have a0 := vanishingDerivative uv r hr mi mf
  have b0 := vanishingDerivative uv r hr qj qf
  have atR := (mf r hr).trans strength
  exact ⟨atR, by simp [law, a0, b0, atR]⟩

assert_no_sorry bearings
assert_no_sorry ordered
assert_no_sorry auxiliary
assert_no_sorry release
end ReciprocalSeam.OnePath
