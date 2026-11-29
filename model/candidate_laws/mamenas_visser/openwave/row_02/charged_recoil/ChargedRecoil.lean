import Mathlib

namespace OPH.MamenasVisser.ChargedRecoil

/-- Summing both sharp SWAP signs removes their interference term. -/
theorem sharp_signs_sum (a b interference : ℝ) :
    (a+b+2*interference)/4 + (a+b-2*interference)/4 = (a+b)/2 := by ring

/-- Five equally offered ring seams yield one half of each incident exchange. -/
theorem pentagon_step (left center right : ℝ) :
    (3*center+(center+left)/2+(center+right)/2)/5 =
      (4/5)*center+(1/10)*(left+right) := by ring

/-- Force-free covariance on each real detector/feedback branch composes
    at arbitrary lengths, including a fixed realized adaptive history. -/
def act {ι : Type*} [Fintype ι] (k : Matrix ι ι ℝ) (v : ι → ℝ) : ι → ℝ :=
  fun i => ∑ j, k i j * v j

def history {ι : Type*} [Fintype ι] :
    List (Matrix ι ι ℝ) → (ι → ℝ) → (ι → ℝ)
  | [], v => v
  | k :: tail, v => history tail (act k v)

theorem act_neg {ι : Type*} [Fintype ι] (k : Matrix ι ι ℝ) (v : ι → ℝ) :
    act k (-v) = -(act k v) := by
  funext i
  simp [act, Finset.sum_neg_distrib]

theorem history_neg {ι : Type*} [Fintype ι] (w : List (Matrix ι ι ℝ)) (v : ι → ℝ) :
    history w (-v) = -(history w v) := by
  induction w generalizing v with
  | nil => rfl
  | cons k tail ih => simpa [history, act_neg] using ih (act k v)

/-- Same reached-port weights for conjugate matter waves, on *each* complete
    selective real-instrument history. The real and imaginary parts propagate
    separately under the registered real Kraus matrices. -/
theorem conjugate_event {ι : Type*} [Fintype ι] (w : List (Matrix ι ι ℝ))
    (re im terminal : ι → ℝ) :
    (∑ i, terminal i * ((history w re i)^2 + (history w (-im) i)^2)) =
       ∑ i, terminal i * ((history w re i)^2 + (history w im i)^2) := by
  simp only [history_neg, Pi.neg_apply, neg_sq]

/-- Pairing positive and negative spectral frequencies cancels the signed
    first moment of an even density spectrum. -/
theorem paired_moment {ι : Type*} [Fintype ι] (ω power : ι → ℝ) :
    (∑ i, (ω i * power i + (-ω i)*power i)) = 0 := by simp

/-- The missing kinetic inference, in natural units. Both physical momentum
    and an energy difference on the *same* particle would be needed. -/
theorem mass_from_recoil {m p gap : ℝ}
    (massShell : (m+gap)^2=m^2+p^2) (nonzero : gap≠0) :
    m=(p^2-gap^2)/(2*gap) := by
  apply (eq_div_iff (mul_ne_zero (by norm_num) nonzero)).mpr
  nlinarith

end OPH.MamenasVisser.ChargedRecoil
