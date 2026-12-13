import Mathlib.Data.Real.Sqrt
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-!
The three-count test on a pure position launch. The contact hypotheses
are unnormalized Bloch coordinates. The choice of the two calibrated
population axes and the identification of T with the transfer probability
are inputs from the two-site law. The spectator has unchanged probability.
-/

namespace ReciprocalSeam.Window

/-- For complex amplitudes a+ib and c+id the observed quadratures are
the odd probability and its quarter-turn variant, each centred by p/2. -/
theorem terminal_signs (a b c d : ℝ) :
    let x := a^2 + b^2
    let y := c^2 + d^2
    let p := x + y
    let odd := ((a-c)^2 + (b-d)^2) / 2
    let phase := ((-b-c)^2 + (a-d)^2) / 2
    4 * ((odd - p/2)^2 + (phase - p/2)^2) + (x-y)^2 = p^2 := by
  dsimp
  ring

/-- The two population axes in their bisector basis are (c,s,0)
and (c,-s,0). Their inner product is 1-2T. The coordinates u,v,w
carry the full pair weight p, including the case p = 0. -/
structure Contact (T p j k : ℝ) where
  c : ℝ
  s : ℝ
  u : ℝ
  v : ℝ
  w : ℝ
  stay : c^2 = 1 - T
  move : s^2 = T
  pure_pair : p^2 = u^2 + v^2 + w^2
  input : 4*j^2 + (c*u + s*v)^2 = p^2
  output : 4*k^2 + (c*u - s*v)^2 = p^2
  input_nonneg : 0 ≤ j
  output_nonneg : 0 ≤ k

/-- The sum-of-squares bound for the two terminal interference contrasts.
No positive lower bound on the contact weight is assumed here. -/
theorem pair_bound {T p j k : ℝ} (h : Contact T p j k) :
    p^2 * min T (1-T) ≤ 2*(j^2 + k^2) := by
  let m := min T (1-T)
  have hs : m ≤ h.s^2 := by rw [h.move]; exact min_le_left _ _
  have hc : m ≤ h.c^2 := by rw [h.stay]; exact min_le_right _ _
  have hsum : h.c^2 + h.s^2 = 1 := by rw [h.stay, h.move]; ring
  have hm : m ≤ 1 := by linarith [sq_nonneg h.s]
  change p^2 * m ≤ _
  linarith only [h.input, h.output, h.pure_pair,
    congrArg (fun t : ℝ => t * m) h.pure_pair,
    congrArg (fun t : ℝ => t * h.u^2) hsum,
    congrArg (fun t : ℝ => t * h.v^2) hsum,
    mul_le_mul_of_nonneg_right hs (sq_nonneg h.u),
    mul_le_mul_of_nonneg_right hc (sq_nonneg h.v),
    mul_le_mul_of_nonneg_right hm (sq_nonneg h.w)]

theorem heavy_pair {T p j k : ℝ} (h : Contact T p j k) (hp : 1/2 ≤ p) :
    Real.sqrt (min T (1-T)) / 4 ≤ max j k := by
  have ht : 0 ≤ min T (1-T) :=
    le_min ((sq_nonneg h.s).trans_eq h.move) ((sq_nonneg h.c).trans_eq h.stay)
  have hlo : (1 : ℝ)/4 ≤ p^2 := by nlinarith
  have hj := le_max_left j k
  have hk := le_max_right j k
  rw [div_le_iff₀ (by norm_num : (0 : ℝ) < 4), Real.sqrt_le_iff]
  constructor
  · linarith [h.input_nonneg]
  · linarith only [pair_bound h, mul_le_mul_of_nonneg_right hlo ht,
      pow_le_pow_left₀ h.input_nonneg hj 2, pow_le_pow_left₀ h.output_nonneg hk 2]

/-- Across consecutive contacts AB or BA, the first spectator joins
the second pair. At least one contact carries half the probability. -/
theorem three_counts {T p q spectator j k l r : ℝ}
    (first : Contact T p j k) (second : Contact T q l r)
    (total : p + spectator = 1) (joins : spectator ≤ q) :
    Real.sqrt (min T (1-T)) / 4 ≤ max (max j k) (max l r) := by
  rcases le_total (1/2 : ℝ) p with large | small
  · exact (heavy_pair first large).trans (le_max_left _ _)
  · exact (heavy_pair second (by linarith)).trans (le_max_right _ _)

assert_no_sorry terminal_signs
assert_no_sorry three_counts

end ReciprocalSeam.Window
