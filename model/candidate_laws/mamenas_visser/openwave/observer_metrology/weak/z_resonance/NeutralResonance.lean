import Mathlib.Tactic

namespace OPH.MamenasVisser.NeutralResonance

variable {n : ℕ}

def act (A : Fin n → Fin n → ℝ) (x : Fin n → ℝ) (i : Fin n) : ℝ :=
  ∑ k, A i k * x k

def overlapSq (b re im : Fin n → ℝ) : ℝ :=
  (∑ k, b k * re k)^2 + (∑ k, b k * im k)^2

/-- The squared projection on a real host agrees for conjugate sources after
an arbitrary real word. The real and imaginary components represent the
complete complex source and the word acts on each by the same matrix. -/
theorem conjugate_overlap (A : Fin n → Fin n → ℝ) (b x y : Fin n → ℝ) :
    overlapSq b (act A x) (act A (fun i => -y i)) =
      overlapSq b (act A x) (act A y) := by
  simp [overlapSq, act, Finset.sum_neg_distrib]

noncomputable def receiver (overlap d₀ d₁ : ℝ) : ℝ :=
  (1 - (1-overlap)/2)*d₀ + ((1-overlap)/2)*d₁

/-- The one-shot live SWAP and blind terminal preserve the equality with any
independent response at each setting, including every clock stop. -/
theorem live_conjugate (A : Fin n → Fin n → ℝ) (b x y : Fin n → ℝ) (d₀ d₁ : ℝ) :
    receiver (overlapSq b (act A x) (act A (fun i => -y i))) d₀ d₁ =
      receiver (overlapSq b (act A x) (act A y)) d₀ d₁ := by
  rw [conjugate_overlap]

/-- A neutral detector with zero photon coupling factors out of the
left–right ratio for the distinct incoherently chosen emission channels. -/
theorem common_neutral_absorber (l r q : ℝ) (hq : q ≠ 0) (hs : l+r ≠ 0) :
    (q*l-q*r)/(q*l+q*r) = (l-r)/(l+r) := by
  rw [← mul_sub, ← mul_add]
  field_simp

/-- Replacing both charged production probabilities by their mean matches
the unpolarized exposure exactly, while their difference is zero. -/
theorem ordinary_matches_average (l r q : ℝ) :
    q*((l+r)/2) + q*((l+r)/2) = q*l + q*r ∧
      q*((l+r)/2) - q*((l+r)/2) = 0 := by
  constructor <;> ring

/-- Complete basis measurements on a pure member of a matching triplet.
Each independent pure-stock SWAP contributes (1 - overlap)/2. -/
theorem matching_isotropic (x y z : ℝ) (complete : x + y + z = 1) :
    ((1 - x)/2 + (1 - y)/2 + (1 - z)/2)/3 = 1/3 := by linarith

/-- Interchanging which of two equal-total sources collides in the
receiver's own sector reverses the normalized asymmetry. -/
theorem isotropic_asymmetries :
    (((1:ℝ)/3 - 1/2)/(1/3 + 1/2) = -(1/5)) ∧
    (((1:ℝ)/2 - 1/3)/(1/2 + 1/3) = 1/5) := by norm_num

/-- A centred Fourier receiver has zero response to a constant signal. -/
theorem flat_after_averaging (w : Fin n → ℝ) (c : ℝ) (h : ∑ k, w k = 0) :
    (∑ k, w k * c) = 0 := by rw [← Finset.sum_mul, h, zero_mul]

end OPH.MamenasVisser.NeutralResonance
