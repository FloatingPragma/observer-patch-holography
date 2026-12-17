import Mathlib.Analysis.Complex.Trigonometric
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace ReciprocalSeamV4.ArmLengths

/-- Pulling the end detector through the last shear yields a unit
translation or no translation. The scalar pressure may depend on e. -/
theorem current (p e : ℝ) :
    e-((1-p)*e+p*(e-1))=p := by ring

theorem shifted (x t : ℝ) :
    Real.sin (x+t)-Real.sin (x-t)=2*Real.sin t*Real.cos x := by
  rw [Real.sin_add,Real.sin_sub]
  ring

noncomputable def window (x : ℝ) :=
  3/2*Real.cos x - 3/5*Real.cos (2*x) + 1/10*Real.cos (3*x)

theorem tail (x : ℝ) :
    1-window x=2/5*(1-Real.cos x)^3 := by
  unfold window
  rw [Real.cos_two_mul,Real.cos_three_mul]
  ring

/-- Quiet readings bound the unsampled part of the current, even when
the hop probability depends on the incoming electric value. -/
theorem bracket (x p : ℝ) (hl : 0 ≤ p) (hu : p ≤ 1) :
    p*window x ≤ p ∧ p ≤ p*window x+(1-window x) := by
  have hc : 0 ≤ 1 - Real.cos x := sub_nonneg.mpr (Real.cos_le_one x)
  have hn : 0 ≤ 1-window x := by
    rw [tail]
    exact mul_nonneg (by norm_num) (pow_nonneg hc _)
  constructor
  · linarith [mul_nonneg hl hn]
  · linarith [mul_nonneg (sub_nonneg.mpr hu) hn]

/-- The arm coefficients are determined by any one full-support mixed
bearing in an independent frame. Each receiver can have its own gain. -/
theorem star {I V : Type} (measure : (I → ℝ) → V)
    (independent : Function.Injective measure) (p f len : I → ℝ) (gain : ℝ)
    (support : ∀ i, p i ≠ 0)
    (bearing : measure (fun i => p i * len i) =
      measure (fun i => gain * f i))
    (law : ∀ i, f i = p i) :
    ∀ i, len i = gain := by
  intro i
  have h : p i * len i = gain * f i := congrFun (independent bearing) i
  rw [law i, mul_comm gain] at h
  exact mul_left_cancel₀ (support i) h

/-- A separate unknown scale on each field coefficient would leave
the arm lengths undetermined. -/
theorem anisotropy (p L : ℝ) (h : L ≠ 0) :
    (p * L) / L = p := mul_div_cancel_right₀ _ h

/-- Compare independent components along PK, PV and PW at the two
endpoints of the passage from P to T. -/
theorem closure (vx wy pv yt pw xt : ℝ) :
    ((-vx,pv,xt)=(-wy,yt,pw)) ↔
    (vx=wy ∧ pv=yt ∧ xt=pw) := by simp

/-- Three local stars and the observed loop earn the nine lengths.
The right hand side is a common choice of scale only. -/
theorem common (pk pv pw vx vh wy wz xt yt : ℝ)
    (p : pk=pv ∧ pw=pv) (v : vx=pv ∧ vh=pv) (w : wy=pw ∧ wz=pw)
    (loop : (-vx,pv,xt)=(-wy,yt,pw)) :
    pk=pv ∧ pw=pv ∧ vx=pv ∧ vh=pv ∧ wy=pv ∧ wz=pv ∧ xt=pv ∧ yt=pv := by
  have h := (closure vx wy pv yt pw xt).mp loop
  exact ⟨p.1,p.2,v.1,v.2,w.1.trans p.2,w.2.trans p.2,h.2.2.trans p.2,h.2.1.symm⟩

/-- Apply this identity separately to each measured spatial component.
Only the net changes in terminal populations enter. -/
theorem displacement {E S : Type} [Fintype E] [Fintype S]
    (inc : E → S → ℝ) (x change : S → ℝ) (j step : E → ℝ)
    (record : ∀ s, change s = ∑ e, inc e s * j e)
    (link : ∀ e, step e = ∑ s, inc e s * x s) :
    ∑ s, x s * change s = ∑ e, step e * j e := by
  simp only [record,link,Finset.mul_sum,Finset.sum_mul]
  rw [Finset.sum_comm]
  apply Finset.sum_congr rfl
  intro e _
  apply Finset.sum_congr rfl
  intro s _
  ring

assert_no_sorry current
assert_no_sorry shifted
assert_no_sorry tail
assert_no_sorry bracket
assert_no_sorry star
assert_no_sorry anisotropy
assert_no_sorry closure
assert_no_sorry common
assert_no_sorry displacement
end ReciprocalSeamV4.ArmLengths
