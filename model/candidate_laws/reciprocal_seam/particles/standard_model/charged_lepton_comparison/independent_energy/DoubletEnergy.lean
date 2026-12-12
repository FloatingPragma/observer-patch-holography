import Mathlib.Tactic

namespace ReciprocalSeam.DoubletEnergy

/-- At a fixed unresolved record, write the three amplitudes as
(a + i b), (c + i d), (e + i f). A weak doublet has zero sum.
The inequality can be summed over all other records. -/
theorem maximum_share (a b c d e f : ℝ) (re : a + c + e = 0) (im : b + d + f = 0) :
    3 * (a^2 + b^2) ≤ 2 * (a^2 + b^2 + c^2 + d^2 + e^2 + f^2) := by
  have ha : a = -(c + e) := by linarith
  have hb : b = -(d + f) := by linarith
  rw [ha, hb]
  nlinarith [sq_nonneg (c - e), sq_nonneg (d - f)]

/-- The two cheapest conditional lower bounds suffice for every
normalized doublet. The first probability is bounded by maximum_share. -/
theorem minimum_work (p q r a b c : ℝ) (total : p + q + r = 1)
    (cap : 3 * p ≤ 2) (hr : 0 ≤ r) (ab : a ≤ b) (bc : b ≤ c) :
    (2 * a + b) / 3 ≤ p * a + q * b + r * c := by
  have spare := mul_nonneg (sub_nonneg.mpr cap) (sub_nonneg.mpr ab)
  have tail := mul_nonneg hr (sub_nonneg.mpr bc)
  have conserve := congrArg (fun x : ℝ => x * b) total
  dsimp at conserve
  nlinarith

/-- A native strict pair has two equally weighted link readings, separated
by three raw thirds. Their extra work above the mean field is exactly 1/8. -/
theorem paired_work (x : ℝ) :
    ((x + 3/2)^2 + (x - 3/2)^2) / 36 = x^2 / 18 + 1/8 := by ring

/-- One effect of a real finite spectral resolution, applied to the
real and imaginary coordinates of a preparation. -/
def effect {ι : Type} [Fintype ι] (P : ι → ι → ℝ) (x y : ι → ℝ) : ℝ :=
  ∑ i, ∑ j, P i j * (x i * x j + y i * y j)

/-- Recording the real part of the expectation of any real projector gives
the same probability for a vector and its conjugate. -/
theorem same_real_effect {ι : Type} [Fintype ι] (P : ι → ι → ℝ) (x y : ι → ℝ) :
    effect P x y = effect P x (fun i => -y i) := by simp [effect]

/-- A nonzero stationary component fixes the common line. -/
private theorem spectral_line {a : ℂ} {e t : ℝ} (h : (e : ℂ) * a = t * a) (ha : a ≠ 0) :
    e = t := by
  exact_mod_cast mul_right_cancel₀ ha h

/-- Any two nonzero doublets have a common nonzero component because
each needs at least two of the three coordinates. So a diagonal electric
reader has at most one line witnessed by pure stationary doublets. -/
theorem unique_stationary_line (a b c x y z : ℂ) (e f g s t : ℝ)
    (h : a + b + c = 0) (k : x + y + z = 0)
    (u : a ≠ 0 ∨ b ≠ 0 ∨ c ≠ 0) (v : x ≠ 0 ∨ y ≠ 0 ∨ z ≠ 0)
    (ha : (e : ℂ) * a = s * a) (hb : (f : ℂ) * b = s * b) (hc : (g : ℂ) * c = s * c)
    (hx : (e : ℂ) * x = t * x) (hy : (f : ℂ) * y = t * y) (hz : (g : ℂ) * z = t * z) :
    s = t := by
  have pair : ∀ {p q r : ℂ}, p + q + r = 0 → (p ≠ 0 ∨ q ≠ 0 ∨ r ≠ 0) →
      (p ≠ 0 ∧ q ≠ 0) ∨ (p ≠ 0 ∧ r ≠ 0) ∨ (q ≠ 0 ∧ r ≠ 0) := by
    intro p q r hs nonzero
    by_cases hp : p = 0
    · simp [hp] at hs nonzero ⊢
      constructor
      · intro hq
        simp [hq] at hs
        simp [hq, hs] at nonzero
      · intro hr
        simp [hr] at hs
        simp [hr, hs] at nonzero
    · by_cases hq : q = 0
      · have hr : r ≠ 0 := by
          intro hr
          simp [hq, hr, hp] at hs
        exact Or.inr (Or.inl ⟨hp, hr⟩)
      · exact Or.inl ⟨hp, hq⟩
  have line1 (l : a ≠ 0) (r : x ≠ 0) := (spectral_line ha l).symm.trans (spectral_line hx r)
  have line2 (l : b ≠ 0) (r : y ≠ 0) := (spectral_line hb l).symm.trans (spectral_line hy r)
  have line3 (l : c ≠ 0) (r : z ≠ 0) := (spectral_line hc l).symm.trans (spectral_line hz r)
  rcases pair h u with ⟨a₁, a₂⟩ | ⟨a₁, a₃⟩ | ⟨a₂, a₃⟩ <;>
    rcases pair k v with ⟨b₁, b₂⟩ | ⟨b₁, b₃⟩ | ⟨b₂, b₃⟩ <;>
    first | exact line1 a₁ b₁ | exact line2 a₂ b₂ | exact line3 a₃ b₃

end ReciprocalSeam.DoubletEnergy

namespace ReciprocalSeam.FiveSiteEnergy

/-- Each of the three pair-exchange contributions is bounded by
three times the larger of the other two. The rates below are those
of the computed invariant representation, with the same origin. -/
theorem triplet_bound (a b c d e z : ℝ)
    (ha : 0 ≤ a) (hb : 0 ≤ b) (hc : 0 ≤ c)
    (hd : 0 ≤ d) (he : 0 ≤ e) (hz : 0 ≤ z) :
    let x := z + 3*b/2 + c + d/2 + e
    let y := z + a + b/2 + c + d/2 + e
    let w := z + a + b/2 + c + 3*d/2
    x ≤ 3 * max y w ∧ y ≤ 3 * max x w ∧ w ≤ 3 * max x y := by
  intro x y w
  have hx : 2*x ≤ 3*(y+w) := by dsimp [x,y,w]; linarith
  have hy : 2*y ≤ 3*(x+w) := by dsimp [x,y,w]; linarith
  have hw : 2*w ≤ 3*(x+y) := by dsimp [x,y,w]; linarith
  exact ⟨by linarith [le_max_left y w, le_max_right y w],
         by linarith [le_max_left x w, le_max_right x w],
         by linarith [le_max_left x y, le_max_right x y]⟩

/-- The two outer singlets can lose work or give a null under any
real phase gradient. The bounds on x and y hold for every cosine. -/
theorem central_kick (a e x y : ℝ) (ha : 0 ≤ a) (he : 0 ≤ e)
    (hx : x ≤ 1) (hy : y ≤ 1) :
    -(a * (1-x) + e * (1-y)) / 2 ≤ 0 := by
  have left := mul_nonneg ha (sub_nonneg.mpr hx)
  have right := mul_nonneg he (sub_nonneg.mpr hy)
  linarith

/-- A nonzero overlap of eigenvectors for a self-adjoint operator
requires one line. The hypothesis is its matrix-element identity. -/
theorem nonorthogonal_lines (e f overlap : ℝ)
    (same : e * overlap = f * overlap) (hne : overlap ≠ 0) :
    e = f := mul_right_cancel₀ hne same

end ReciprocalSeam.FiveSiteEnergy

namespace ReciprocalSeam.ChargeProbe

/-- Compare two orders of known electric writes. The c4 exposure is one third
of the action unit used in the work reading. -/
theorem shared_link (field a b : ℝ) :
    ((field + a + b)^2 - (field + b)^2 - (field + a)^2 + field^2) / 108
      = a * b / 54 := by ring

/-- A packet of weight 3/4 on one line and 1/4 on a second line.
Both the additivity and the ordering of the energies drop out. -/
theorem phase_return (x y : ℝ) (unit : x^2 + y^2 = 1) :
    ((3*x+1)/4)^2 + ((3*y)/4)^2 = 5/8 + 3*x/8 := by
  nlinarith

/-- Bound the peak probability for the detuned neutral probe. -/
theorem peak (d p : ℝ) (hp : p ≤ 1) :
    p / (1+d^2) ≤ 1 / (1+d^2) := by
  exact div_le_div_of_nonneg_right hp (by positivity)

/-- The equal spacings of all accepted unit-gain triples survive an
arbitrary unit and zero. -/
theorem preserve_equal_steps (x a b : ℝ) :
    2 * (a * (x+1) + b) = (a*x + b) + (a*(x+2)+b) := by ring

end ReciprocalSeam.ChargeProbe
