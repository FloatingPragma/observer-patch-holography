import Journal

/-! A single accepted label, viewed by its source or by its receiver.
    Public slots may coarsen the receiver identity. -/
namespace V5Common.Screen

noncomputable section
variable {ι κ σ : Type} [Fintype ι] [Fintype κ] [Fintype σ]

def disclosure (a : κ → ℝ) (K : κ → ι → ℝ) (b : κ → ℝ) (i : ι) :=
  ∑ j, a j * K j i * b j

/-- The slot distribution is fixed. Its marginal counts each joint
    offer wᵢ aⱼ Kⱼᵢ once, with the receiver's own ticket bⱼ. -/
theorem rate (c : ℝ) (m : σ → ℝ) (d : σ → ι → ℝ)
    (w : ι → ℝ) (a : κ → ℝ) (K : κ → ι → ℝ) (b q : κ → ℝ)
    {p : ι → ℝ → ℝ} {F : ι → ℝ}
    (mass : ∀ l, ∑ i, d l i = 1)
    (marginal : ∀ i, ∑ l, m l * d l i = w i * disclosure a K b i)
    (ref : ∀ i, p i 0 = 1/2) (dp : ∀ i, HasDerivAt (p i) (F i) 0)
    (arrival : ∀ j, q j = ∑ i, w i * K j i * F i) :
    HasDerivAt (fun x => Journal.entropy c m d (fun i => p i x))
      (Real.log 2 * ∑ j, a j * b j * q j) 0 := by
  have h := Journal.prefix_rate c m d w (disclosure a K b) mass marginal ref dp
  have eq : ∑ i, w i * (disclosure a K b i * F i) = ∑ j, a j * b j * q j := by
    simp only [disclosure, arrival, Finset.sum_mul, Finset.mul_sum]
    rw [Finset.sum_comm]
    refine Finset.sum_congr rfl fun j _ => Finset.sum_congr rfl fun i _ => ?_
    ring
  rw [eq] at h
  exact h

/-- The geometric sum is supplied by the calibrated fixed-volume ruler.
    The finite algebra requires positive lapse on the surveyed cells. -/
theorem fixedVolume {S : ℝ → ℝ} {C : ℝ} {a b q W s h : κ → ℝ}
    (reports : HasDerivAt S (Real.log 2 * ∑ j, a j * b j * q j) 0)
    (hs : ∀ j, 0 < s j)
    (ticket : ∀ j, b j = 3*Real.pi*W j/s j)
    (response : ∀ j, h j = 4*s j*q j)
    (ruler : C = (3/Real.pi) * ∑ j, (Real.pi^2/4)*a j*W j*h j/(s j)^2) :
    HasDerivAt S (Real.log 2 * C) 0 := by
  have eq : ∑ j, a j * b j * q j = C := by
    rw [ruler, Finset.mul_sum]
    refine Finset.sum_congr rfl fun j _ => ?_
    rw [ticket j, response j]
    have pos := hs j
    field_simp
  rw [eq] at reports
  exact reports

assert_no_sorry rate
assert_no_sorry fixedVolume
#print axioms rate
#print axioms fixedVolume

end
end V5Common.Screen
