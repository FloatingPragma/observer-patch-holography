import Mathlib.Analysis.Calculus.MeanValue
import Mathlib.Analysis.Calculus.Deriv.Inv
import Mathlib.Analysis.Calculus.Deriv.Mul
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! Static spherical exterior. f=(dr/dℓ)^2, w is the squared clock rate.
    The rest and boosted regional balances are hypotheses. These lemmas
    do not assign a proper clock, an energy or an area to a journal. -/
namespace StaticExterior

/-- A calibrated integral m of the material energy, weighted by dr/dℓ.
    The central regularity constant is set by the reference station. -/
theorem enclosed (I : Set ℝ) (ho : IsOpen I) (hc : IsPreconnected I)
    (f e : ℝ → ℝ) (η : ℝ) (hf : DifferentiableOn ℝ f I)
    (he : DifferentiableOn ℝ e I)
    (rest : ∀ x ∈ I, 2*η*(1-f x-x*deriv f x) = deriv e x)
    {a b : ℝ} (ha : a ∈ I) (hb : b ∈ I)
    (ref : 2*η*(a*(1-f a)) = e a) :
    2*η*(b*(1-f b)) = e b := by
  let h := fun x : ℝ => 2*η*(x*(1-f x)) - e x
  have dz (x : ℝ) (hx : x ∈ I) : HasDerivAt h 0 x := by
    have F := (hf.differentiableAt (ho.mem_nhds hx)).hasDerivAt
    have E := (he.differentiableAt (ho.mem_nhds hx)).hasDerivAt
    convert ((((hasDerivAt_id' x).mul ((hasDerivAt_const x (1:ℝ)).sub F)).const_mul
      (2*η)).sub E) using 1
    simp only [Pi.sub_apply]
    rw [← rest x hx]
    ring
  have eq := ho.is_const_of_deriv_eq_zero hc
    (show DifferentiableOn ℝ h I from fun x hx => (dz x hx).differentiableAt.differentiableWithinAt)
    (fun {x} hx => (dz x hx).deriv) hb ha
  unfold h at eq
  linarith

/-- The rest contraction and any nonzero radial rapidity suffice in a static patch.
    Here t is sinh²(rapidity), R and P are r² times the rest and radial contractions. -/
theorem pair (t R P : ℝ) (ht : 0 < t) (rest : R = 0)
    (moving : (1+t)*R+t*P = 0) : P = 0 := by
  rw [rest, mul_zero, zero_add] at moving
  exact (mul_eq_zero.mp moving).resolve_left ht.ne'

/-- Exterior first integrals from two balances on a connected interval.
    The differential equations are the multiplied-out spherical contractions,
    with the tensor identification supplied by the geometric branch. -/
theorem exterior (I : Set ℝ) (ho : IsOpen I) (hc : IsPreconnected I)
    (f w : ℝ → ℝ) (hf : DifferentiableOn ℝ f I) (hw : DifferentiableOn ℝ w I)
    (pos : ∀ x ∈ I, 0 < x ∧ 0 < f x)
    (rest : ∀ x ∈ I, 1-f x-x*deriv f x = 0)
    (pressure : ∀ x ∈ I, (f x-1)*w x+x*f x*deriv w x = 0)
    {a b : ℝ} (ha : a ∈ I) (hb : b ∈ I) :
    b*(1-f b) = a*(1-f a) ∧ w b / f b = w a / f a := by
  let m := fun x : ℝ => x*(1-f x)
  let n := fun x : ℝ => w x / f x
  have dm (x : ℝ) (hx : x ∈ I) : HasDerivAt m 0 x := by
    have F := (hf.differentiableAt (ho.mem_nhds hx)).hasDerivAt
    convert (hasDerivAt_id' x).mul ((hasDerivAt_const x (1:ℝ)).sub F) using 1
    simp only [Pi.sub_apply]
    linarith [rest x hx]
  have dn (x : ℝ) (hx : x ∈ I) : HasDerivAt n 0 x := by
    have F := (hf.differentiableAt (ho.mem_nhds hx)).hasDerivAt
    have W := (hw.differentiableAt (ho.mem_nhds hx)).hasDerivAt
    obtain ⟨h, p⟩ := pos x hx
    convert W.div F p.ne' using 1
    have z : deriv w x * f x - w x * deriv f x = 0 := by
      apply mul_left_cancel₀ h.ne'
      linear_combination pressure x hx + w x * rest x hx
    rw [z, zero_div]
  exact ⟨ho.is_const_of_deriv_eq_zero hc
    (show DifferentiableOn ℝ m I from fun x hx => (dm x hx).differentiableAt.differentiableWithinAt)
    (fun {x} hx => (dm x hx).deriv) hb ha,
    ho.is_const_of_deriv_eq_zero hc
    (show DifferentiableOn ℝ n I from fun x hx => (dn x hx).differentiableAt.differentiableWithinAt)
    (fun {x} hx => (dn x hx).deriv) hb ha⟩

/-- A released massive body, and the signed change of the angle to the
    outward marker per radian around the source. The geodesic and
    optical-angle laws are explicit hypotheses, independent of the source. -/
theorem records (r f w dw X M η inward turn : ℝ) (hr : 0 < r)
    (hw : 0 < w) (hx : 0 < X) (he : 0 < η) (hm : 0 < M)
    (radial : X^2 = f) (energy : 2*η*(r*(1-f)) = M)
    (pressure : (f-1)*w+r*f*dw = 0)
    (release : 2*w*inward = f*dw)
    (angle : 2*w*turn = 2*w*(1-X)+r*X*dw) :
    inward = M/(4*η*r^2) ∧ turn = 1-X+r*inward/X ∧ 0 < inward ∧ 0 < turn := by
  have h1 : r*2*inward = 1-f := by
    apply mul_left_cancel₀ hw.ne'
    linear_combination r * release + pressure
  have pull : inward = M/(4*η*r^2) := by
    apply (eq_div_iff (by positivity : 4*η*r^2 ≠ 0)).mpr
    linear_combination 2*η*r * h1 + energy
  have slope : turn = 1-X+r*inward/X := by
    field_simp
    apply mul_left_cancel₀ (show 2*w ≠ 0 by positivity)
    linear_combination X * angle - r * release + r*dw * radial
  have pi : 0 < inward := by rw [pull]; positivity
  have lt : X < 1 := by nlinarith [mul_pos hr pi]
  refine ⟨pull, slope, pi, ?_⟩
  rw [slope]
  exact add_pos (sub_pos.mpr lt) (by positivity)

/-- A relative clock measurement removes the unknown global normalization. -/
theorem clock (a b fa fb wa wb : ℝ) (ha : 0 < a) (h : a < b)
    (hfa : 0 < fa) (hfb : 0 < fb) (hw : 0 < wa) (small : fa < 1)
    (mass : b*(1-fb) = a*(1-fa)) (rate : wb / fb = wa / fa) :
    wa / wb = fa / fb ∧ wa < wb := by
  have hf : fa < fb := by
    have : 0 < b*(fb-fa) := by nlinarith [mul_pos (sub_pos.mpr h) (sub_pos.mpr small)]
    exact sub_pos.mp (pos_of_mul_pos_right this (by linarith : 0 ≤ b))
  have cross := (div_eq_div_iff hfb.ne' hfa.ne').mp rate
  have gt : wa < wb := by
    apply lt_of_mul_lt_mul_right _ hfa.le
    nlinarith [mul_lt_mul_of_pos_left hf hw]
  exact ⟨(div_eq_div_iff (hw.trans gt).ne' hfb.ne').mpr (by linarith), gt⟩

/-- Exact residual identity. A finite bound follows by triangle inequality.
    R and B are r² times the two observed exterior contractions. -/
theorem residual (M η r f t P R B a : ℝ)
    (moving : B = (1+t)*R + t*P) (motion : 2*r*a = 1-f+P) :
    t*(4*η*r^2*a-M) = t*(2*η*r*(1-f)-M) + 2*η*r*(B-(1+t)*R) := by
  linear_combination 2*η*r*t * motion - 2*η*r * moving

#print axioms clock
#print axioms residual
#print axioms enclosed
#print axioms pair
#print axioms exterior
#print axioms records
end StaticExterior
