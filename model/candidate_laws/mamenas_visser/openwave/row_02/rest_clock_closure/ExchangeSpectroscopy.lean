import Mathlib.Tactic

open ComplexConjugate

namespace OPH.MamenasVisser.ExchangeSpectroscopy

/-- Unnormalized even and odd projectors 1±s. Divide by four for a sharp SWAP read.
The identity holds for any operator x and does not require commuting x with s. -/
theorem unread_branches {R : Type*} [Ring R] (s x : R) :
    (1+s)*x*(1+s) + (1-s)*x*(1-s) = 2*(x+s*x*s) := by noncomm_ring

/-- Take the difference of the signed branches to retain the cross terms. -/
theorem signed_branches {R : Type*} [Ring R] (s x : R) :
    (1+s)*x*(1+s) - (1-s)*x*(1-s) = 2*(s*x+x*s) := by noncomm_ring

/-- The two possible exchange paths have phase factors a and b.
After both native sharp reads a fixed sign pair and ordering has weight
p |a±b|²/16. A coherent pair of balanced exchanges instead has total
transfer weight p |a+b|²/4. -/
theorem path_probabilities (p : ℝ) (a b : ℂ)
    (ha : Complex.normSq a = 1) (hb : Complex.normSq b = 1) :
    p * Complex.normSq (a+b) / 16 = p * (1+(a*conj b).re)/8 ∧
    p * Complex.normSq (a-b) / 16 = p * (1-(a*conj b).re)/8 ∧
    p * Complex.normSq (a+b) / 4 = p * (1+(a*conj b).re)/2 := by
  rw [Complex.normSq_add, Complex.normSq_sub, ha, hb]
  constructor
  · ring
  constructor <;> ring

/-- Each ordering of two different terminal labels occurs in four histories.
Here p is the incident probability of the donor label; c is the relative phase cosine. -/
theorem inclusive_receiver (p c : ℝ) :
    p*(1+c)/8 + p*(1-c)/8 + p*(1-c)/8 + p*(1+c)/8 = p/2 := by ring

/-- The same four histories, taken in both terminal orders with sign product, read the phase. -/
theorem recorded_fringe (p c : ℝ) :
    2*(p*(1+c)/8 - p*(1-c)/8 - p*(1-c)/8 + p*(1+c)/8) = p*c := by ring

/-- Every complete contact exchanges the diagonal populations with probability one half.
Further contacts leave this receiver mean fixed when intervening motions preserve the labels. -/
theorem continued_averaging (p q : ℝ) :
    ((p+q)/2 + (p+q)/2)/2 = (p+q)/2 := by ring

/-- Any additive change in the energy assigned to a fixed-number sector cancels
from its work histories. The function f may be nonlinear in the number. -/
theorem occupied_offset (before after : ℝ) (f : ℕ → ℝ) (n : ℕ) :
    (after + f n) - (before + f n) = after-before := by ring

/-- A passive interpretation of both observed terminal meters would require one
lower gap l in every interval: disjoint lower and upper constraints refute it. -/
theorem inconsistent_passive_gap {l a b : ℝ} (lower : a ≤ l) (upper : l ≤ b)
    (apart : b < a) : False := by linarith

end OPH.MamenasVisser.ExchangeSpectroscopy
