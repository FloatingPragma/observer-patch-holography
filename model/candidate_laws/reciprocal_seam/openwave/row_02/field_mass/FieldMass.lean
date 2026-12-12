import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic.Ring

/-! Inverting signed receiver increments on the Level 202 face aperture.
The family assumes uniform hopping a, exposed-side weight b and local
squared gap μ. The chart, event pairing and source-free window are
hypotheses. The inversion supplies no material tag or energy calibration. -/

namespace ReciprocalSeam.FieldMass

/-- Coefficient multiplying the local reading at a face with d neighbours. -/
def z (d a b μ : ℝ) : ℝ := 2 - d * a - (6 - d) * b - μ

/-- The boundary contribution and the local term enter the same coefficient. -/
theorem fixed_degree_ambiguity (d a b μ t : ℝ) :
    z d a (b + t) (μ - (6 - d) * t) = z d a b μ := by
  unfold z
  ring

/-- A strip has four exposed sides. For a resolved harmonic the two
neighbour readings sum to 2 cos(k) times the central reading. -/
theorem strip_shell {a b μ x y prev next θ k : ℝ} (hx : x ≠ 0)
    (hs : y = 2 * Real.cos k * x)
    (ht : prev + next = 2 * Real.cos θ * x)
    (hr : next = z 2 a b μ * x - prev + a * y) :
    2 - 2 * Real.cos θ = μ + 4 * b + a * (2 - 2 * Real.cos k) := by
  apply mul_right_cancel₀ hx
  rw [hr, hs] at ht
  unfold z at ht
  calc
    _ = 2 * x - 2 * Real.cos θ * x := by ring
    _ = _ := by rw [← ht]; ring

theorem strip_rest {a b μ x prev next θ : ℝ} (hx : x ≠ 0)
    (ht : prev + next = 2 * Real.cos θ * x)
    (hr : next = z 2 a b μ * x - prev + a * (2 * x)) :
    2 - 2 * Real.cos θ = μ + 4 * b := by
  have h := strip_shell (k := 0) hx (by rw [Real.cos_zero]; ring) ht hr
  simpa using h

/-- The two side branches of face 0 are faces 24 and 26. Both are quiet
through record 3. At record 4 the additional neighbour of 24 is quiet.
The first contrast between their diagonal coefficients enters F6. -/
theorem echoes {a z₃ z₂ N₂ N₃ N₄ N₅ F₃ F₄ F₅ F₆ U₄ V₄ U₅ V₅ : ℝ}
    (hF₃ : F₃ = z₃ * 0 - 0 + a * (N₂ + 0 + 0))
    (hF₄ : F₄ = z₃ * F₃ - 0 + a * (N₃ + 0 + 0))
    (hU₄ : U₄ = z₃ * 0 - 0 + a * (F₃ + 0 + 0))
    (hV₄ : V₄ = z₂ * 0 - 0 + a * (F₃ + 0))
    (hF₅ : F₅ = z₃ * F₄ - F₃ + a * (N₄ + U₄ + V₄))
    (hU₅ : U₅ = z₃ * U₄ - 0 + a * (F₄ + V₄ + 0))
    (hV₅ : V₅ = z₂ * V₄ - 0 + a * (F₄ + U₄))
    (hF₆ : F₆ = z₃ * F₅ - F₄ + a * (N₅ + U₅ + V₅)) :
    F₃ = a * N₂ ∧ F₄ = z₃ * F₃ + a * N₃ ∧
    F₅ = z₃ * F₄ - F₃ + a * (N₄ + 2 * a * F₃) ∧
    F₆ = z₃ * F₅ - F₄ + a * (N₅ + 2 * a * F₄ + a * F₃ * (z₃ + z₂ + 2 * a)) := by
  refine ⟨by simpa using hF₃, by simpa using hF₄, ?_, ?_⟩
  · rw [hF₅, hU₄, hV₄]
    ring
  · rw [hF₆, hU₅, hV₅, hU₄, hV₄]
    ring

/-- Invert only the two receivers. F5 appears as a reading here. Its
independent prediction in `echoes` can be checked separately. -/
noncomputable def decode (N₂ N₃ N₅ F₃ F₄ F₅ F₆ : ℝ) : ℝ × ℝ × ℝ :=
  let a := F₃ / N₂
  let z₃ := (F₄ - a * N₃) / F₃
  let z₂ := (F₆ - z₃ * F₅ + F₄ - a * N₅ - 2 * a^2 * F₄) / (a^2 * F₃) - z₃ - 2 * a
  let b := a + z₃ - z₂
  (a, b, 2 - 3 * a - 3 * b - z₃)

theorem recover {N₂ N₃ N₅ F₃ F₄ F₅ F₆ a b μ : ℝ}
    (hn : N₂ ≠ 0) (hf : F₃ ≠ 0)
    (h₃ : F₃ = a * N₂)
    (h₄ : F₄ = z 3 a b μ * F₃ + a * N₃)
    (h₆ : F₆ = z 3 a b μ * F₅ - F₄ +
      a * (N₅ + 2 * a * F₄ + a * F₃ * (z 3 a b μ + z 2 a b μ + 2 * a))) :
    decode N₂ N₃ N₅ F₃ F₄ F₅ F₆ = (a, b, μ) := by
  have ha : a ≠ 0 := fun h => hf (by rw [h₃, h, zero_mul])
  have ga : F₃ / N₂ = a := (div_eq_iff hn).mpr h₃
  have g₃ : (F₄ - a * N₃) / F₃ = z 3 a b μ :=
    (div_eq_iff hf).mpr (by rw [h₄]; ring)
  have g₂ : (F₆ - z 3 a b μ * F₅ + F₄ - a * N₅ - 2 * a^2 * F₄) /
      (a^2 * F₃) = z 3 a b μ + z 2 a b μ + 2 * a := by
    apply (div_eq_iff (mul_ne_zero (pow_ne_zero 2 ha) hf)).mpr
    rw [h₆]
    ring
  have gb : a + z 3 a b μ - (z 3 a b μ + z 2 a b μ + 2 * a - z 3 a b μ - 2 * a) = b := by
    unfold z
    ring
  dsimp only [decode]
  rw [ga, g₃, g₂, gb]
  have gm : 2 - 3 * a - 3 * b - z 3 a b μ = μ := by unfold z; ring
  rw [gm]

/-- A candidate fits the three observations used for calibration. -/
def Fits (N₂ N₃ N₅ F₃ F₄ F₅ F₆ a b μ : ℝ) : Prop :=
  F₃ = a * N₂ ∧ F₄ = z 3 a b μ * F₃ + a * N₃ ∧
  F₆ = z 3 a b μ * F₅ - F₄ +
    a * (N₅ + 2 * a * F₄ + a * F₃ * (z 3 a b μ + z 2 a b μ + 2 * a))

/-- The same nonzero first arrivals make the entire triple unique. -/
theorem unique {N₂ N₃ N₅ F₃ F₄ F₅ F₆ a b μ a' b' μ' : ℝ}
    (hn : N₂ ≠ 0) (hf : F₃ ≠ 0)
    (p : Fits N₂ N₃ N₅ F₃ F₄ F₅ F₆ a b μ)
    (q : Fits N₂ N₃ N₅ F₃ F₄ F₅ F₆ a' b' μ') :
    (a, b, μ) = (a', b', μ') := by
  obtain ⟨p₃, p₄, p₆⟩ := p
  obtain ⟨q₃, q₄, q₆⟩ := q
  exact (recover hn hf p₃ p₄ p₆).symm.trans (recover hn hf q₃ q₄ q₆)

/-- Exact change in the decoded squared gap when only F6 changes.
This is a single-reading sensitivity, with all earlier increments fixed.
Interpret the decoder only at nonzero N2 and F3. -/
theorem sixth_sensitivity (N₂ N₃ N₅ F₃ F₄ F₅ F₆ δ : ℝ) :
    (decode N₂ N₃ N₅ F₃ F₄ F₅ (F₆ + δ)).2.2 -
      (decode N₂ N₃ N₅ F₃ F₄ F₅ F₆).2.2 =
      3 * δ / ((F₃ / N₂)^2 * F₃) := by
  dsimp only [decode]
  generalize F₃ / N₂ = a
  generalize (F₄ - a * N₃) / F₃ = z₃
  ring

/-- Both end faces touch each other and the middle face. Their difference
cancels the middle reading, even when the middle face has a side branch. -/
theorem guide_difference {a b μ L M R Lp Rp Ln Rn : ℝ}
    (hl : Ln = z 2 a b μ * L - Lp + a * (M + R))
    (hr : Rn = z 2 a b μ * R - Rp + a * (L + M)) :
    Ln - Rn = (2 - (4 * b + μ) - 3 * a) * (L - R) - (Lp - Rp) := by
  rw [hl, hr]
  unfold z
  ring

/-- With zero initial difference, the nonuniform return and a separate
single-hop calibration predict the uniform squared gap. -/
theorem pilot_gap {a b μ pilot hop T₁ T₂ : ℝ}
    (hp : pilot ≠ 0) (ht : T₁ ≠ 0) (hc : hop = a * pilot)
    (hd : T₂ = (2 - (4 * b + μ) - 3 * a) * T₁ - 0) :
    2 - T₂ / T₁ - 3 * (hop / pilot) = 4 * b + μ := by
  rw [(div_eq_iff hp).mpr hc, (div_eq_iff ht).mpr (hd.trans (sub_zero _))]
  ring

/-- The sum of the three readings on the closed triangle isolates the
uniform component. -/
theorem narrow_sum {a b μ L M R Lp Mp Rp Ln Mn Rn : ℝ}
    (hl : Ln = z 2 a b μ * L - Lp + a * (M + R))
    (hm : Mn = z 2 a b μ * M - Mp + a * (L + R))
    (hr : Rn = z 2 a b μ * R - Rp + a * (L + M)) :
    Ln + Mn + Rn = (2 - (4 * b + μ)) * (L + M + R) - (Lp + Mp + Rp) := by
  rw [hl, hm, hr]
  unfold z
  ring

/-- Opening one additional side at the middle face changes its local
coefficient and admits the reading H of the fourth listener. -/
theorem wide_sum {a b μ L M R H Lp Mp Rp Ln Mn Rn : ℝ}
    (hl : Ln = z 2 a b μ * L - Lp + a * (M + R))
    (hm : Mn = z 3 a b μ * M - Mp + a * (L + R + H))
    (hr : Rn = z 2 a b μ * R - Rp + a * (L + M)) :
    Ln + Mn + Rn = (2 - (4 * b + μ)) * (L + M + R) - (Lp + Mp + Rp) +
      (b - a) * M + a * H := by
  rw [hl, hm, hr]
  unfold z
  ring

/-- The widened aperture separates the two contributions to the gap
from simultaneous records, provided the middle response is resolved. -/
theorem guide_recover {a b μ y₀ S Sp Sn M H : ℝ}
    (hm : M ≠ 0) (hy : y₀ = 4 * b + μ)
    (hs : Sn = (2 - (4 * b + μ)) * S - Sp + (b - a) * M + a * H) :
    b = a + (Sn - (2 - y₀) * S + Sp - a * H) / M ∧ μ = y₀ - 4 * b := by
  have h : (Sn - (2 - y₀) * S + Sp - a * H) / M = b - a := by
    apply (div_eq_iff hm).mpr
    rw [hs, hy]
    ring
  rw [h, hy]
  constructor <;> ring

/-- At an interior site the signed circulation has no exposed side.
Two linearly independent responses separate propagation from a common
restoring term. Neither coefficient needs the value of the other. -/
theorem interior {u v p q D E a μ : ℝ}
    (h : u*q - v*p ≠ 0) (first : D = μ*u + a*p) (second : E = μ*v + a*q) :
    (D*q - E*p)/(u*q - v*p) = μ ∧ (u*E - v*D)/(u*q - v*p) = a := by
  rw [first, second]
  constructor <;> apply (div_eq_iff h).2 <;> ring

/-- The intercept is unaffected by neighbour gain when the signed sum
of the six spatial differences vanishes. -/
theorem flat_response {u prev next a μ lap : ℝ} (hu : u ≠ 0) (hl : lap = 0)
    (step : 2*u - prev - next = a*lap + μ*u) :
    (2*u - prev - next)/u = μ := by
  apply (div_eq_iff hu).2
  rw [step, hl, mul_zero, zero_add]

/-- Map a spatially calibrated local mode to its measured temporal symbol.
At zero spatial eigenvalue the temporal symbol is the common coefficient. -/
theorem interior_phase {u prev next a μ lap spatialValue θ : ℝ} (hu : u ≠ 0)
    (spatial : lap = spatialValue*u) (temporal : prev + next = 2 * Real.cos θ * u)
    (step : 2*u - prev - next = a*lap + μ*u) :
    2 - 2 * Real.cos θ = μ + a * spatialValue := by
  apply mul_right_cancel₀ hu
  calc
    _ = 2*u - (2 * Real.cos θ * u) := by ring
    _ = 2*u - prev - next := by rw [← temporal]; ring
    _ = _ := by rw [step, spatial]; ring

end ReciprocalSeam.FieldMass
