import ObserverPatchHolography.EinsteinBranch.StationarityReadout
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Deriv
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Util.AssertNoSorry

/-!
# From a saturated ceiling at fixed volume to two registered rulers

**What is read.** Named observers read, along a two-sided family of preparations with parameter
`t`, the volume of one matched region, its entropy `S(t)`, its boundary area `A(t)`, and the
lengths `x(t)`, `y(t)` of two rulers on one patch of the boundary, in units of their lengths in
the quiet preparation `t = 0`.

**What is assumed.** The volume is constant near `t = 0`. The sum `S + η A` stays below a ceiling
that depends on the volume alone, and it equals the ceiling at `t = 0`. The gain `η` is positive,
and the readings are differentiable at `t = 0`. The ceiling, the gain and the identification of
the readings with one matched region are premises of every theorem that names them. No theorem of
this module derives them from the repair law.

**What follows.** The first changes cancel, `S' + η A' = 0`
(`StationarityReadout.saturated_ceiling_on_fixed_volume_path`). For two rulers that meet at a right
angle in the quiet preparation and span a patch of quiet area `A₀`, the area rate of the patch is
`A₀ (x' + y')` (`orthogonal_area_rate`, `patch_area_rate`). A measured `x'` fixes the forecast
`y' = -S'/(η A₀) - x'` of the second ruler (`second_ruler_forecast`), and one of the two rates is
at most `-S'/(2 η A₀)` (`two_rulers_at_fixed_volume`). `two_rulers_on_one_patch` states the three
conclusions from the readings of the patch. For finite changes on matched patches, a new area
below `q²` times the old area forces one stretch below `q` (`some_stretch_below_of_area_lt`), and
two preparations beside a saturated reference bound the mean area excess by the entropy deficit
(`midpoint_area_bound`).
-/

open Filter
open scoped Topology BigOperators

namespace OPH.EinsteinBranch.FixedVolumeRulers

/-- Two rulers have unit length and meet at a right angle in the quiet preparation. The change
of their included angle drops out of the first change of the area ratio `x y sin θ`, which is
`x' + y'`. -/
theorem orthogonal_area_rate (x y angle : ℝ → ℝ) (dx dy dθ : ℝ)
    (hx : HasDerivAt x dx 0) (hy : HasDerivAt y dy 0)
    (hθ : HasDerivAt angle dθ 0) (x0 : x 0 = 1) (y0 : y 0 = 1)
    (θ0 : angle 0 = Real.pi / 2) :
    HasDerivAt (fun t => x t * y t * Real.sin (angle t)) (dx + dy) 0 := by
  have hs := (Real.hasDerivAt_sin (angle 0)).comp 0 hθ
  simpa [Function.comp_def, x0, y0, θ0] using (hx.mul hy).mul hs

/-- The boundary area is a remainder plus one patch of quiet area `A₀` that two unit rulers at a
right angle span. If the remainder has zero first change, the area rate is `A₀ (x' + y')`. -/
theorem patch_area_rate (area rest x y angle : ℝ → ℝ) (A₀ dx dy dθ : ℝ)
    (patch : ∀ t, area t = rest t + A₀ * (x t * y t * Real.sin (angle t)))
    (hrest : HasDerivAt rest 0 0)
    (hx : HasDerivAt x dx 0) (hy : HasDerivAt y dy 0) (hθ : HasDerivAt angle dθ 0)
    (x0 : x 0 = 1) (y0 : y 0 = 1) (θ0 : angle 0 = Real.pi / 2) :
    HasDerivAt area (A₀ * (dx + dy)) 0 := by
  have hp := orthogonal_area_rate x y angle dx dy dθ hx hy hθ x0 y0 θ0
  have e : area = fun t => rest t + A₀ * (x t * y t * Real.sin (angle t)) := funext patch
  have h : HasDerivAt (fun t => rest t + A₀ * (x t * y t * Real.sin (angle t)))
      (0 + A₀ * (dx + dy)) 0 := hrest.add (hp.const_mul A₀)
  rw [zero_add] at h
  rw [e]
  exact h

/-- Three rulers on an equilateral star in the tangent plane have the length rates `xx`,
`xx/4 + 3yy/4 + √3 xy/2` and `xx/4 + 3yy/4 - √3 xy/2`. Two thirds of their sum is the fractional
area rate `xx + yy`, and the mixed strain `xy` cancels. -/
theorem three_rates (xx xy yy : ℝ) :
    (2/3 : ℝ) * (xx + (xx/4 + 3*yy/4 + Real.sqrt 3*xy/2) +
      (xx/4 + 3*yy/4 - Real.sqrt 3*xy/2)) = xx + yy := by ring

/-- Three registered length rates `a`, `b`, `c` whose two-thirds sum is the fractional area rate
`slope` include one that is at most `slope/2`. With a negative area rate one registered pair of
stations draws closer. -/
theorem a_registered_direction (a b c slope : ℝ)
    (h : (2/3 : ℝ)*(a+b+c) = slope) :
    a ≤ slope/2 ∨ b ≤ slope/2 ∨ c ≤ slope/2 := by
  by_contra! contra
  rcases contra with ⟨ha,hb,hc⟩
  linarith

/-- At a saturated ceiling at fixed volume with gain `η > 0`, let the area rate be `A (x' + y')`
for a patch of quiet area `A > 0`. Then one of the two ruler rates is at most `-S'/(2 η A)`.
The ceiling, the gain and the area rate of the patch are hypotheses. -/
theorem two_rulers_at_fixed_volume
    (volume entropy area ceiling : ℝ → ℝ) (η A ds dx dy : ℝ)
    (hη : 0 < η) (hA : 0 < A)
    (fixed : ∀ᶠ t in 𝓝 (0 : ℝ), volume t = volume 0)
    (bound : ∀ᶠ t in 𝓝 (0 : ℝ), entropy t + η * area t ≤ ceiling (volume t))
    (saturated : entropy 0 + η * area 0 = ceiling (volume 0))
    (hs : HasDerivAt entropy ds 0) (ha : HasDerivAt area (A*(dx+dy)) 0) :
    dx ≤ -ds/(2*η*A) ∨ dy ≤ -ds/(2*η*A) := by
  have h := StationarityReadout.saturated_ceiling_on_fixed_volume_path
    volume entropy area ceiling η ds (A*(dx+dy)) fixed bound saturated hs ha
  have hd : 0 < 2*η*A := by positivity
  by_contra! neg
  have h₁ := (div_lt_iff₀ hd).mp neg.1
  have h₂ := (div_lt_iff₀ hd).mp neg.2
  linarith only [h₁, h₂, h]

/-- Under the hypotheses of `two_rulers_at_fixed_volume`, the rate of the first ruler fixes the
rate of the second: `y' = -S'/(η A) - x'`. An observer who has read `x'` can seal this forecast
before the report of the second ruler arrives. -/
theorem second_ruler_forecast
    (volume entropy area ceiling : ℝ → ℝ) (η A ds dx dy : ℝ)
    (hη : 0 < η) (hA : 0 < A)
    (fixed : ∀ᶠ t in 𝓝 (0 : ℝ), volume t = volume 0)
    (bound : ∀ᶠ t in 𝓝 (0 : ℝ), entropy t + η * area t ≤ ceiling (volume t))
    (saturated : entropy 0 + η * area 0 = ceiling (volume 0))
    (hs : HasDerivAt entropy ds 0) (ha : HasDerivAt area (A*(dx+dy)) 0) :
    dy = -ds/(η*A) - dx := by
  have h := StationarityReadout.saturated_ceiling_on_fixed_volume_path
    volume entropy area ceiling η ds (A*(dx+dy)) fixed bound saturated hs ha
  have hd : η * A ≠ 0 := (mul_pos hη hA).ne'
  rw [eq_sub_iff_add_eq, eq_div_iff hd]
  linear_combination h

/-- Two rulers on one patch. At a saturated ceiling at fixed volume with gain `η > 0`, let the
whole first change of the boundary area lie on one patch of quiet area `A₀ > 0`, spanned by two
rulers of unit quiet length at a right angle. Then the area rate is `A₀ (x' + y')`, the forecast
of the second ruler is `y' = -S'/(η A₀) - x'`, and one of the two rates is at most
`-S'/(2 η A₀)`. -/
theorem two_rulers_on_one_patch
    (volume entropy area ceiling rest x y angle : ℝ → ℝ) (η A₀ ds dx dy dθ : ℝ)
    (hη : 0 < η) (hA : 0 < A₀)
    (fixed : ∀ᶠ t in 𝓝 (0 : ℝ), volume t = volume 0)
    (bound : ∀ᶠ t in 𝓝 (0 : ℝ), entropy t + η * area t ≤ ceiling (volume t))
    (saturated : entropy 0 + η * area 0 = ceiling (volume 0))
    (hs : HasDerivAt entropy ds 0)
    (patch : ∀ t, area t = rest t + A₀ * (x t * y t * Real.sin (angle t)))
    (hrest : HasDerivAt rest 0 0)
    (hx : HasDerivAt x dx 0) (hy : HasDerivAt y dy 0) (hθ : HasDerivAt angle dθ 0)
    (x0 : x 0 = 1) (y0 : y 0 = 1) (θ0 : angle 0 = Real.pi / 2) :
    HasDerivAt area (A₀ * (dx + dy)) 0 ∧ dy = -ds/(η*A₀) - dx ∧
      (dx ≤ -ds/(2*η*A₀) ∨ dy ≤ -ds/(2*η*A₀)) := by
  have ha := patch_area_rate area rest x y angle A₀ dx dy dθ patch hrest hx hy hθ x0 y0 θ0
  exact ⟨ha,
    second_ruler_forecast volume entropy area ceiling η A₀ ds dx dy hη hA fixed bound saturated
      hs ha,
    two_rulers_at_fixed_volume volume entropy area ceiling η A₀ ds dx dy hη hA fixed bound
      saturated hs ha⟩

/-- Finite changes on matched patches. Patch `i` has the old area `w i > 0` and is stretched by
the factors `s₁ i, s₂ i ≥ 0` along two directions. If the new total area is below `q²` times the
old total with `q > 0`, then one stretch of one patch is below `q`. -/
theorem some_stretch_below_of_area_lt
    {ι : Type*} (patches : Finset ι) (w s₁ s₂ : ι → ℝ) (A₀ A₁ q : ℝ)
    (hweight : ∀ i ∈ patches, 0 < w i)
    (hscale : ∀ i ∈ patches, 0 ≤ s₁ i ∧ 0 ≤ s₂ i)
    (hq : 0 < q)
    (hbase : ∑ i ∈ patches, w i = A₀)
    (hnew : ∑ i ∈ patches, w i * (s₁ i * s₂ i) = A₁)
    (hloss : A₁ < q ^ 2 * A₀) :
    ∃ i ∈ patches, s₁ i < q ∨ s₂ i < q := by
  classical
  by_contra noSmall
  have lower (i : ι) (hi : i ∈ patches) : q ≤ s₁ i ∧ q ≤ s₂ i :=
    ⟨le_of_not_gt (fun h => noSmall ⟨i, hi, Or.inl h⟩),
     le_of_not_gt (fun h => noSmall ⟨i, hi, Or.inr h⟩)⟩
  have products : (∑ i ∈ patches, w i * (q*q)) ≤
      ∑ i ∈ patches, w i * (s₁ i * s₂ i) := by
    apply Finset.sum_le_sum
    intro i hi
    exact mul_le_mul_of_nonneg_left
      (mul_le_mul (lower i hi).1 (lower i hi).2 hq.le (hscale i hi).1)
      (hweight i hi).le
  rw [← Finset.sum_mul, hbase, hnew, ← pow_two, mul_comm A₀] at products
  exact (not_lt_of_ge products) hloss

/-- Three preparations of one volume `V` have entropies and areas `(sMinus, aMinus)`,
`(sCenter, aCenter)` and `(sPlus, aPlus)`. If the middle one attains the ceiling of `V` and the
other two lie below it, then `η` times the mean area excess over the middle is at most the entropy
deficit of the mean. -/
theorem midpoint_area_bound (ceiling : ℝ → ℝ)
    (η V sMinus sCenter sPlus aMinus aCenter aPlus : ℝ)
    (saturated : sCenter + η * aCenter = ceiling V)
    (minus_le : sMinus + η * aMinus ≤ ceiling V)
    (plus_le : sPlus + η * aPlus ≤ ceiling V) :
    η * ((aMinus + aPlus) / 2 - aCenter) ≤ sCenter - (sMinus + sPlus) / 2 := by
  linarith only [saturated, minus_le, plus_le]

assert_no_sorry orthogonal_area_rate
assert_no_sorry patch_area_rate
assert_no_sorry three_rates
assert_no_sorry a_registered_direction
assert_no_sorry two_rulers_at_fixed_volume
assert_no_sorry second_ruler_forecast
assert_no_sorry two_rulers_on_one_patch
assert_no_sorry some_stretch_below_of_area_lt
assert_no_sorry midpoint_area_bound

#print axioms orthogonal_area_rate
#print axioms patch_area_rate
#print axioms three_rates
#print axioms a_registered_direction
#print axioms two_rulers_at_fixed_volume
#print axioms second_ruler_forecast
#print axioms two_rulers_on_one_patch
#print axioms some_stretch_below_of_area_lt
#print axioms midpoint_area_bound

end OPH.EinsteinBranch.FixedVolumeRulers
