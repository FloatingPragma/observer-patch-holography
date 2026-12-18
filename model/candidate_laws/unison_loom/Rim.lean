import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-!
Tangent calibration of a chosen Loom reader. Fix the reference q₀,v₀
once, with q the outer probability and v the squared preparation radius.
Input moments conditional on the preparation are E F = q and
E (F H) = q h(s,v). The detector and its Gaussian moment are separate
premises. No proper metric or fixed-volume survey is inferred here.

The inside record has either a single blank or one of four fair labels.
When blank, four labels remain possible outside. This register differs
from the three reports of D in Cut.lean.
-/

namespace Loom.Rim
noncomputable section
open Real

def h (s v : ℝ) := exp (-s*(1-v))/2
def c (s v₀ : ℝ) := h s v₀ * (1-s*v₀)

/-- F and H are the realized outer bit and bounded meter response.
The same affine formula at q,h gives the mean under the stated moments. -/
def reader (s gain q₀ v₀ F H : ℝ) :=
  1/2 + gain * (F*(H-c s v₀) - q₀*v₀*s*h s v₀)

def flag (s gain q₀ v₀ q v : ℝ) := reader s gain q₀ v₀ q (h s v)

theorem valid {s gain q₀ v₀ F H : ℝ}
    (hs : s ∈ Set.Icc (0 : ℝ) 1) (hg : gain ∈ Set.Icc (0 : ℝ) (1/2))
    (hq : q₀ ∈ Set.Icc (0 : ℝ) 1) (hv : v₀ ∈ Set.Icc (0 : ℝ) 1)
    (hf : F ∈ Set.Icc (0 : ℝ) 1) (hh : H ∈ Set.Icc (0 : ℝ) 1) :
    reader s gain q₀ v₀ F H ∈ Set.Icc (0 : ℝ) 1 := by
  have hp : 0 < h s v₀ := by unfold h; positivity
  have ht : h s v₀ ≤ 1/2 := by
    have e := Real.exp_le_one_iff.mpr
      (mul_nonpos_of_nonpos_of_nonneg (neg_nonpos.mpr hs.1) (sub_nonneg.mpr hv.2))
    unfold h
    linarith
  have hmul := mul_le_one₀ hs.2 hv.1 hv.2
  have hc : 0 ≤ c s v₀ := mul_nonneg hp.le (sub_nonneg.mpr hmul)
  have hd : 0 ≤ q₀*v₀*s*h s v₀ :=
    mul_nonneg (mul_nonneg (mul_nonneg hq.1 hv.1) hs.1) hp.le
  have hcd : c s v₀ + q₀*v₀*s*h s v₀ ≤ 1/2 := by
    have e := mul_nonneg (sub_nonneg.mpr hq.2)
      (mul_nonneg (mul_nonneg hv.1 hs.1) hp.le)
    unfold c
    linarith
  have lo : -(1/2 : ℝ) ≤ F*(H-c s v₀) - q₀*v₀*s*h s v₀ := by
    linarith [mul_nonneg hf.1 hh.1, mul_nonneg (sub_nonneg.mpr hf.2) hc]
  have hi : F*(H-c s v₀) - q₀*v₀*s*h s v₀ ≤ 1 := by
    linarith [mul_le_one₀ hf.2 hh.1 hh.2, mul_nonneg hf.1 hc]
  unfold reader
  constructor <;> linarith [hg.2, mul_le_mul_of_nonneg_left lo hg.1,
    mul_le_mul_of_nonneg_left hi hg.1]

theorem reference (s gain q₀ v₀ : ℝ) : flag s gain q₀ v₀ q₀ v₀ = 1/2 := by
  unfold flag reader c
  ring

/-- Measured interaction residual and measured gate residual.
Their expectations vanish separately under the two moment premises. -/
theorem residual (s gain q₀ v₀ Q V F H : ℝ) :
    reader s gain q₀ v₀ F H - flag s gain q₀ v₀ Q V =
      gain * ((F*H - Q*h s V) - c s v₀*(F-Q)) := by
  unfold flag reader
  ring

/-- The constants used by rim.py at q₀ = 1/2, v₀ = (3/4)^2. -/
theorem calibration :
    h (1/3) (9/16) = exp (-7/48)/2 ∧
    c (1/3) (9/16) = 13*exp (-7/48)/32 ∧
    (1/2)*(9/16)*(1/3)*h (1/3) (9/16) = 3*exp (-7/48)/64 ∧
    (1/2)*(1/3)*h (1/3) (9/16) = exp (-7/48)/12 := by
  unfold c h
  rw [show -(1/3 : ℝ)*(1-9/16) = -7/48 by norm_num]
  exact ⟨rfl, by ring, by ring, by ring⟩

variable {q v : ℝ → ℝ} {dq dv : ℝ}

theorem moment_rate (s : ℝ) (hv : HasDerivAt v dv 0) :
    HasDerivAt (fun t => h s (v t)) (s*h s (v 0)*dv) 0 := by
  have d := (((hasDerivAt_const (0 : ℝ) 1).sub hv).const_mul (-s)).exp
  unfold h
  convert d.div_const 2 using 1
  simp only [Pi.sub_apply]
  ring

theorem flag_rate (s gain : ℝ) (hq : HasDerivAt q dq 0) (hv : HasDerivAt v dv 0) :
    HasDerivAt (fun t => flag s gain (q 0) (v 0) (q t) (v t))
      (gain*s*h s (v 0)*(dq*v 0 + q 0*dv)) 0 := by
  have d := hq.mul ((moment_rate s hv).sub_const (c s (v 0)))
  convert ((d.sub_const (q 0*v 0*s*h s (v 0))).const_mul gain).const_add (1/2) using 1
  unfold c
  ring

/-- A finite displacement in radius is a strict control against replacing
the response by its tangent everywhere. -/
theorem above_tangent {s gain q₀ v₀ Q V : ℝ} (hs : 0 < s) (hg : 0 < gain)
    (hq : 0 < Q) (hv : V ≠ v₀) :
    1/2 + gain*s*h s v₀*(Q*V - q₀*v₀) < flag s gain q₀ v₀ Q V := by
  have e := Real.add_one_lt_exp (mul_ne_zero hs.ne' (sub_ne_zero.mpr hv))
  have hx : h s V = h s v₀ * exp (s*(V-v₀)) := by
    unfold h
    rw [show -s*(1-V) = -s*(1-v₀)+s*(V-v₀) by ring, Real.exp_add]
    ring
  have hp : 0 < h s v₀ := by unfold h; positivity
  have d := mul_lt_mul_of_pos_left e (mul_pos (mul_pos hg hq) hp)
  unfold flag reader c
  rw [hx]
  linarith

def S (p : ℝ) := -p*log p - (1-p)*log ((1-p)/4)
def K (p : ℝ) := p*log 4

theorem stock (p : ℝ) : S p + K p = -p*log p - (1-p)*log (1-p) + log 4 := by
  unfold S K
  by_cases h : p = 1
  · simp [h]
  rw [Real.log_div (sub_ne_zero.mpr (Ne.symm h)) (by norm_num)]
  ring

private theorem strict (p : ℝ) (hp : 0 ≤ p) (hne : p ≠ 1/2) :
    -p*log p < p*log 2 + 1/2 - p := by
  rcases hp.eq_or_lt with h | h
  · subst p; norm_num
  have h2 : 0 < 2*p := by linarith
  have hn : 1/(2*p) ≠ 1 := by
    intro he
    apply hne
    linarith [(div_eq_iff h2.ne').mp he]
  have t := Real.log_lt_sub_one_of_pos (one_div_pos.mpr h2) hn
  rw [Real.log_div one_ne_zero h2.ne', Real.log_one,
    Real.log_mul (by norm_num) h.ne'] at t
  have ht := mul_lt_mul_of_pos_left t h
  rw [mul_sub p (1/(2*p)) 1, show p*(1/(2*p)) = 1/2 by field_simp] at ht
  linarith

theorem attained : S (1/2) + K (1/2) = log 8 := by
  rw [stock, show (1:ℝ)-1/2 = 1/2 by norm_num,
    Real.log_div one_ne_zero (by norm_num), log_one,
    show (8:ℝ) = 2*4 by norm_num, log_mul (by norm_num) (by norm_num)]
  ring

theorem maximum {p : ℝ} (hp : p ∈ Set.Icc (0 : ℝ) 1) :
    S p + K p ≤ log 8 ∧ (S p + K p = log 8 ↔ p = 1/2) := by
  by_cases he : p = 1/2
  · subst p; exact ⟨attained.le, iff_of_true attained rfl⟩
  have h : S p + K p < log 8 := by
    rw [stock, show (8:ℝ) = 2*4 by norm_num, log_mul (by norm_num) (by norm_num)]
    have hne : 1-p ≠ 1/2 := by intro eq; apply he; linarith
    linarith [strict p hp.1 he, strict (1-p) (sub_nonneg.mpr hp.2) hne]
  exact ⟨h.le, iff_of_false h.ne he⟩

theorem stock_rate {p : ℝ → ℝ} {dp : ℝ} (hp : HasDerivAt p dp 0) (h₀ : p 0 = 1/2) :
    HasDerivAt (fun t => S (p t) + K (p t)) 0 0 := by
  have a := hp.mul (hp.log (by rw [h₀]; norm_num))
  have b := (hasDerivAt_const (0 : ℝ) 1).sub hp
  have d := b.mul (b.log (by simp [h₀]; norm_num))
  simp_rw [stock, neg_mul]
  convert (a.neg.sub d).add_const (log 4) using 1
  simp only [Pi.sub_apply, h₀, show (1:ℝ)-1/2 = 1/2 by norm_num]
  ring

def eta (s gain v₀ α : ℝ) := gain*s*h s v₀*log 4/α

/-- The angular area specified by the statistical ruler. -/
def area (α Q V : ℝ) := α*(Q*V)

/-- A strict change of squared radius gives a gap when the gate is open.
When Q is zero the tangent is exact regardless of the radius. -/
theorem tangent_bound {s gain q₀ v₀ Q V : ℝ}
    (hs : 0 < s) (hg : 0 < gain) (hq : 0 ≤ Q) :
    let T := 1/2 + gain*s*h s v₀*(Q*V - q₀*v₀)
    T ≤ flag s gain q₀ v₀ Q V ∧
      (T = flag s gain q₀ v₀ Q V ↔ Q = 0 ∨ V = v₀) := by
  by_cases he : Q = 0 ∨ V = v₀
  · have eq : 1/2 + gain*s*h s v₀*(Q*V - q₀*v₀) = flag s gain q₀ v₀ Q V := by
      unfold flag reader c
      rcases he with hq' | hv
      · rw [hq']; ring
      · rw [hv]; ring
    exact ⟨eq.le, iff_of_true eq he⟩
  · have hl := above_tangent (q₀ := q₀) hs hg (lt_of_le_of_ne hq
      (fun e => he (Or.inl e.symm))) (show V ≠ v₀ from fun e => he (Or.inr e))
    exact ⟨hl.le, iff_of_false hl.ne he⟩

/-- A global ceiling on the whole valid family. The two gaps are the
entropy deficit and the excess of K over the tangent angular response.
Strictly positive reference admission and radius identify both coordinates. -/
theorem global_maximum {s gain α q₀ v₀ Q V : ℝ}
    (hs : 0 < s) (hg : 0 < gain) (ha : 0 < α)
    (hq₀ : 0 < q₀) (hv₀ : 0 < v₀) (hq : 0 ≤ Q)
    (hp : flag s gain q₀ v₀ Q V ∈ Set.Icc (0 : ℝ) 1) :
    let p := flag s gain q₀ v₀ Q V
    let d := eta s gain v₀ α * (area α Q V - area α q₀ v₀)
    S p + d ≤ log 8 - K (1/2) ∧
      (S p + d = log 8 - K (1/2) ↔ Q = q₀ ∧ V = v₀) := by
  let T := 1/2 + gain*s*h s v₀*(Q*V - q₀*v₀)
  have id : eta s gain v₀ α * (area α Q V - area α q₀ v₀) = K T - K (1/2) := by
    unfold eta area K T
    field_simp
    ring
  have hl := tangent_bound (q₀ := q₀) (v₀ := v₀) (V := V) hs hg hq
  have hlog : 0 < log 4 := log_pos (by norm_num)
  have hK : K T ≤ K (flag s gain q₀ v₀ Q V) :=
    mul_le_mul_of_nonneg_right hl.1 hlog.le
  have hm := maximum hp
  dsimp only
  rw [id]
  refine ⟨by linarith [hm.1], ?_⟩
  constructor
  · intro he
    have full := hm.2.mp (by linarith [hm.1])
    have touch : T = flag s gain q₀ v₀ Q V := by
      apply mul_right_cancel₀ hlog.ne'
      change K T = K (flag s gain q₀ v₀ Q V)
      linarith [hm.1]
    have hh : 0 < h s v₀ := by unfold h; positivity
    have nz := (mul_pos (mul_pos hg hs) hh).ne'
    have product : Q*V = q₀*v₀ := by
      apply sub_eq_zero.mp
      have hzero : gain*s*h s v₀*(Q*V - q₀*v₀) = 0 :=
        add_left_cancel ((touch.trans full).trans (add_zero _).symm)
      exact (mul_eq_zero.mp hzero).resolve_left nz
    have hne : Q ≠ 0 := by
      intro hz
      rw [hz, zero_mul] at product
      exact (mul_pos hq₀ hv₀).ne' product.symm
    have hv := (hl.2.mp touch).resolve_left hne
    rw [hv] at product
    exact ⟨mul_right_cancel₀ hv₀.ne' product, hv⟩
  · rintro ⟨rfl, rfl⟩
    unfold T
    rw [reference, sub_self, mul_zero, add_zero, sub_self, add_zero]
    linarith [attained]

/-- In the calibration used by rim.py, every admission and squared radius
in the closed unit interval gives a valid probability and the same ceiling. -/
theorem loom_maximum {α Q V : ℝ} (ha : 0 < α)
    (hq : Q ∈ Set.Icc (0 : ℝ) 1) (hv : V ∈ Set.Icc (0 : ℝ) 1) :
    let p := flag (1/3) (1/2) (1/2) (9/16) Q V
    let d := eta (1/3) (1/2) (9/16) α * (area α Q V - area α (1/2) (9/16))
    S p + d ≤ log 8 - K (1/2) ∧
      (S p + d = log 8 - K (1/2) ↔ Q = 1/2 ∧ V = 9/16) := by
  have hm : h (1/3) V ∈ Set.Icc (0 : ℝ) 1 := by
    unfold h
    refine ⟨by positivity, ?_⟩
    have he := Real.exp_le_one_iff.mpr
      (mul_nonpos_of_nonpos_of_nonneg (show -(1/3 : ℝ) ≤ 0 by norm_num)
        (sub_nonneg.mpr hv.2))
    linarith
  exact global_maximum (by norm_num) (by norm_num) ha (by norm_num) (by norm_num) hq.1
    (valid (by constructor <;> norm_num) (by constructor <;> norm_num)
      (by constructor <;> norm_num) (by constructor <;> norm_num) hq hm)

/-- Angular reading α q v in a fixed calibration. This holds for every
differentiable path, hence also on any independently matched volume path. -/
theorem stationarity (s gain : ℝ) {α : ℝ} (ha : 0 < α)
    (hq : HasDerivAt q dq 0) (hv : HasDerivAt v dv 0) :
    HasDerivAt (fun t =>
      S (flag s gain (q 0) (v 0) (q t) (v t)) +
      eta s gain (v 0) α * (α * (q t*v t))) 0 0 := by
  have dp := flag_rate s gain hq hv
  have dK := dp.mul_const (log 4)
  have dA := ((hq.mul hv).const_mul α).const_mul (eta s gain (v 0) α)
  have d := stock_rate dp (reference s gain (q 0) (v 0))
  convert (d.sub dK).add dA using 1
  · funext t
    simp [K]
  · unfold eta
    field_simp
    ring

assert_no_sorry valid
assert_no_sorry reference
assert_no_sorry residual
assert_no_sorry calibration
assert_no_sorry moment_rate
assert_no_sorry flag_rate
assert_no_sorry above_tangent
assert_no_sorry stock
assert_no_sorry attained
assert_no_sorry maximum
assert_no_sorry stock_rate
assert_no_sorry tangent_bound
assert_no_sorry global_maximum
assert_no_sorry loom_maximum
assert_no_sorry stationarity

end
end Loom.Rim
