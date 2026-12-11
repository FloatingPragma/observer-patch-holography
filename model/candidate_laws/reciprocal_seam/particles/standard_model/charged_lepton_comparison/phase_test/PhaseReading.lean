import Mathlib.Analysis.InnerProductSpace.Basic
import Mathlib.Tactic

namespace ReciprocalSeam.PhaseReading

/-- At an address the second and third returns, normalized by the first
return to the same power, determine the two real invariants of its circulant.
Here p + it is the oriented link coefficient relative to the first return. -/
theorem recover_invariants (p t m₂ m₃ : ℝ)
    (two : m₂ = 1 + 2*(p^2+t^2))
    (three : m₃ = 1 + 6*(p^2+t^2) + 2*(p^3-3*p*t^2)) :
    (m₂-1)/2 = p^2+t^2 ∧ (m₃-3*m₂+2)/2 = p^3-3*p*t^2 := by
  rw [two, three]
  constructor <;> ring

/-- The polynomial recovered from the return readings gives all three centered
roots, including multiplicity, in an arbitrary common positive normalization. -/
theorem centered_characteristic (p t x : ℝ) :
    (x-2*p)*(x+p-Real.sqrt 3*t)*(x+p+Real.sqrt 3*t) =
      x^3-3*(p^2+t^2)*x-2*(p^3-3*p*t^2) := by
  have h : Real.sqrt 3 ^ 2 = (3 : ℝ) := Real.sq_sqrt (by norm_num)
  linear_combination (-(x-2*p)*t^2)*h

/-- A common rest-energy conversion cancels in each ratio. -/
theorem rest_ratio (s x y : ℝ) (hs : 0 < s) (hx : 0 < 1+x) :
    (s*(1+y)^2)/(s*(1+x)^2) = ((1+y)/(1+x))^2 := by
  have h : 1+x ≠ 0 := ne_of_gt hx
  field_simp

/-- At equal elapsed times in equal inventories an independent arbitrary
energy per constituent cannot be seen by the relative phase meter. -/
theorem common_dwell (left right k n t : ℝ) :
    (left+k*n)*t - (right+k*n)*t = left*t - right*t := by ring

/-- A common additive energy changes a positive unequal energy ratio. -/
theorem offset_changes_ratio (lo hi k : ℝ) (h : lo < hi) (hk : 0 < k) :
    (hi+k)*lo < hi*(lo+k) := by nlinarith [mul_pos (sub_pos.mpr h) hk]

/-- After dividing by x*y*z, the right side is the sign certificate for
strict decrease of Q under a common positive energy offset. -/
theorem offset_slope_numerator (x y z : ℝ) :
    (x^2+y^2+z^2)*(y*z+x*z+x*y)-3*(x+y+z)*x*y*z =
      (x+y)*(x-y)^2*z + (y+z)*(y-z)^2*x + (z+x)*(z-x)^2*y := by ring

/-- Unit-area isolated hexagon, zero incremental face flux at preparation,
h = 1/3, and oriented primary electric circulation g. -/
theorem isolated_first_crest (g : ℝ) (hg : 0 < g) :
    let f₁ := -g/3
    let f₂ := (4/3)*f₁
    let f₃ := (4/3)*f₂-f₁
    (-f₁) < -f₂ ∧ (-f₃) < -f₂ ∧ (-f₂) / 18 = 2*g/81 := by
  dsimp
  constructor
  · linarith
  constructor
  · linarith
  · ring

theorem extreme_phase : (2 : ℝ)*9/81 = 2/9 := by norm_num

/-- The isolated hexagon recurrence preserves its quadratic form exactly. -/
theorem isolated_invariant (x y : ℝ) :
    let z := 4*x/3-y
    z^2+x^2-4*z*x/3 = x^2+y^2-4*x*y/3 := by dsimp; ring

/-- With zero initial flux and first flux -g/3, the invariant bounds
every later flux without searching longer exposures. -/
theorem isolated_all_times (x y g : ℝ) (invariant : x^2+y^2-4*x*y/3 = g^2/9) :
    5*x^2 ≤ g^2 := by nlinarith [sq_nonneg (y-2*x/3)]

/-- The c5 modal covariance p(w) = w/(2 Ω(w)) over the entire spectrum
admitted by the area-weighted corner identity, at h = 1/3. -/
theorem modal_variance_floor (w Ω : ℝ) (hw : 0 ≤ w) (hu : w ≤ 9)
    (hΩ : 0 < Ω) (disp : Ω^2 = w*(1-w/36)) :
    w/(3*Real.sqrt 3) ≤ w/(2*Ω) := by
  have capped : w*(1-w/36) ≤ 27/4 := by
    nlinarith [mul_nonneg (show 0 ≤ 9-w by linarith) (show 0 ≤ 27-w by linarith)]
  have h3 : Real.sqrt 3 ^ 2 = (3 : ℝ) := Real.sq_sqrt (by norm_num)
  have hs : (3*Real.sqrt 3)^2 = (27 : ℝ) := by rw [mul_pow, h3]; norm_num
  have bound : 2*Ω ≤ 3*Real.sqrt 3 := by
    apply le_of_sq_le_sq _ (by positivity)
    rw [hs]; nlinarith
  exact div_le_div_of_nonneg_left hw (by positivity) bound

/-- On a unit hexagon K_ff=6. The local quadratic weights z_i are
nonnegative squared spectral coordinates and sum z_i w_i = K_ff. -/
theorem hexagon_variance_floor {ι : Type*} [Fintype ι] (z w p : ι → ℝ)
    (hz : ∀ i, 0 ≤ z i) (hmode : ∀ i, w i/(3*Real.sqrt 3) ≤ p i)
    (moment : ∑ i, z i*w i = 6) : 2/Real.sqrt 3 ≤ ∑ i, z i*p i := by
  calc
    2/Real.sqrt 3 = (∑ i, z i*w i)/(3*Real.sqrt 3) := by rw [moment]; ring
    _ = ∑ i, z i*(w i/(3*Real.sqrt 3)) := by rw [Finset.sum_div]; simp only [mul_div_assoc]
    _ ≤ _ := Finset.sum_le_sum (fun i _ => mul_le_mul_of_nonneg_left (hmode i) (hz i))

/-- Cauchy–Schwarz for two displacements of equal squared length D, with
equal mutual separation, bounds their cyclic overlap phase. The real part
of the inner product is D/2. Angular variables here are unwrapped. -/
theorem gaussian_phase_budget (D re im : ℝ) (hD : 0 ≤ D)
    (equilateral : 2*re = D) (cs : re^2+im^2 ≤ D^2) :
    |im| ≤ Real.sqrt 3 * D / 2 := by
  have hr : re = D/2 := by linarith
  rw [hr] at cs
  have h3 : Real.sqrt 3 ^ 2 = (3 : ℝ) := Real.sq_sqrt (by norm_num)
  have hs : (Real.sqrt 3 * D / 2)^2 = 3*D^2/4 := by rw [div_pow, mul_pow, h3]; ring
  have nonneg : 0 ≤ Real.sqrt 3 * D / 2 := by positivity
  apply le_of_sq_le_sq _ nonneg
  rw [sq_abs, hs]
  nlinarith

/-- The bound directly on three equal observed displacement lengths in an
arbitrary complex inner-product space, after translating the first to zero. -/
theorem coherent_triangle {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℂ E]
    (u v : E) (D : ℝ) (hu : ‖u‖^2 = D) (hv : ‖v‖^2 = D) (hd : ‖u-v‖^2 = D) :
    |(inner ℂ u v).im| ≤ Real.sqrt 3 * D / 2 := by
  have polar := @norm_sub_sq ℂ E _ _ _ u v
  change ‖u-v‖^2 = ‖u‖^2 - 2*(inner ℂ u v).re + ‖v‖^2 at polar
  rw [hd, hu, hv] at polar
  apply gaussian_phase_budget D (inner ℂ u v).re (inner ℂ u v).im
  · rw [← hu]; positivity
  · linarith
  · have cs := norm_inner_le_norm (𝕜 := ℂ) u v
    have sq : ‖inner ℂ u v‖^2 ≤ (‖u‖ * ‖v‖)^2 := pow_le_pow_left₀ (norm_nonneg _) cs 2
    rw [Complex.sq_norm, Complex.normSq_apply, mul_pow, hu, hv] at sq
    nlinarith

/-- Unequal moduli are allowed in a Gaussian factor of a product response.
Use the longest side as the first displacement. Here d and b are squared
lengths and d+b-2*re is the third squared length. -/
theorem gaussian_diameter (D d b re im : ℝ) (hd : 0 ≤ d) (hD : d ≤ D)
    (h₂ : b ≤ d) (h₃ : d+b-2*re ≤ d) (cs : re^2+im^2 ≤ d*b) :
    |im| ≤ Real.sqrt 3 * D / 2 := by
  have hm : b-re+d/4 ≤ 3*d/4 := by linarith
  have hp := mul_le_mul_of_nonneg_left hm hd
  have hi : im^2 ≤ 3*d^2/4 := by nlinarith [sq_nonneg (re-d/2)]
  have h3 : Real.sqrt 3 ^ 2 = (3 : ℝ) := Real.sq_sqrt (by norm_num)
  have hs : (Real.sqrt 3 * d / 2)^2 = 3*d^2/4 := by rw [div_pow, mul_pow, h3]; ring
  calc
    |im| ≤ Real.sqrt 3 * d / 2 := by
      apply le_of_sq_le_sq _ (by positivity)
      rwa [sq_abs, hs]
    _ ≤ Real.sqrt 3 * D / 2 := by gcongr

/-- The symmetric two-dimensional part of the three equally spaced winding
histories has determinant (1 - V²)². The antisymmetric line has value 1 - V⁴. -/
theorem winding_even_determinant (v : ℝ) :
    (1+v^4)-2*v^2 = (1-v^2)^2 := by ring

/-- One native neutral and one charged moving order with equal weights. If
the one-turn visibility reaches Koide balance, four times the squared
two-turn visibility is at most 9/8, below the 2 required by balance. -/
theorem intact_pair_visibility (v c : ℝ) (hv : 0 ≤ v) (h1 : v ≤ 1)
    (single : v^2 + 2*v*c = 1) :
    1+v^8+2*v^4*(2*c^2-1) ≤ 9/8 := by
  have h2 : (2*v*c)^2 = (1-v^2)^2 := congrArg (fun x : ℝ => x^2) (show 2*v*c=1-v^2 by linarith)
  have h6 : v^6 ≤ v^4 := pow_le_pow_of_le_one hv h1 (by decide)
  have h8 : v^8 ≤ v^4 := pow_le_pow_of_le_one hv h1 (by decide)
  nlinarith [congrArg (fun x : ℝ => v^2*x) h2, sq_nonneg (4*v^2-1)]

/-- A scale-free necessary condition on all three Gaussian winding rates.
The input rates have sum three. It holds at every achievable visibility. -/
theorem winding_spectrum (v mid prod : ℝ)
    (hm : mid = 1-v^4) (hp : prod = (1-v^2)^2) :
    (mid+prod)^2 = 4*prod := by rw [hm, hp]; ring

/-- At the middle line, the even block's characteristic polynomial is
negative throughout 0 < V < 1, so the odd line lies between the even lines. -/
theorem odd_between_even (v : ℝ) (hv : 0 < v) (hlt : v < 1) :
    ((1-v^4)-1)*((1-v^4)-(1+v^4))-2*v^2 < 0 := by
  have hp : v^6 < 1 := by simpa using pow_lt_pow_left₀ hlt (le_of_lt hv) (by decide : 6 ≠ 0)
  calc
    _ = 2*v^2*(v^6-1) := by ring
    _ < 0 := mul_neg_of_pos_of_neg (by positivity) (by linarith)

end ReciprocalSeam.PhaseReading
