import Mathlib.Tactic
import Mathlib.Util.AssertNoSorry

/-! A comparison between field records with and without a stationary compact
source. Each step may use a different registered face set or probe impulse.
The stationary edge difference has zero curl in each of them. -/
namespace OPH.ReciprocalSeam.NeutralFieldSource

structure Stroke (E B : Type*) [AddCommGroup E] [AddCommGroup B] where
  curl : E →+ B
  scatter : B →+ E
  impulse : E

variable {E B : Type*} [AddCommGroup E] [AddCommGroup B]

def advance (k : Stroke E B) (p : E × B) : E × B :=
  let launched := p.1 + k.impulse
  let face := p.2 - k.curl launched
  (launched + k.scatter face, face)

def shifted (g : E) (p : E × B) : E × B := (p.1 + g, p.2)

theorem curl_free_step (k : Stroke E B) (g : E) (p : E × B) (quiet : k.curl g = 0) :
    advance k (shifted g p) = shifted g (advance k p) := by
  have rearrange : p.1 + g + k.impulse = p.1 + k.impulse + g := by abel
  simp only [advance, shifted, rearrange, map_add, quiet, add_zero]
  congr 1
  abel

def replay (steps : List (Stroke E B)) (p : E × B) : E × B :=
  steps.foldl (fun q k => advance k q) p

theorem curl_free_route (steps : List (Stroke E B)) (g : E)
    (quiet : ∀ k ∈ steps, k.curl g = 0) (p : E × B) :
    replay steps (shifted g p) = shifted g (replay steps p) := by
  induction steps generalizing p with
  | nil => rfl
  | cons k ks ih =>
    change replay ks (advance k (shifted g p)) = shifted g (replay ks (advance k p))
    rw [curl_free_step k g p (quiet k (by simp))]
    exact ih (fun x h => quiet x (by simp [h])) _

/-- A common booked impulse cancels even when the background radiates. -/
theorem advance_difference (k : Stroke E B) (p q : E × B) :
    advance k p - advance k q = advance { k with impulse := 0 } (p-q) := by
  ext <;> simp [advance, map_sub, map_add] <;> abel

/-- Four source/probe arms have identical probe contrasts for every common
finite schedule when their initial probe contrasts agree. The background
in each arm is free to propagate, including through the same detector. -/
theorem equal_tag_contrast (steps : List (Stroke E B)) (p q r s : E × B)
    (same : p-q = r-s) : replay steps p - replay steps q = replay steps r - replay steps s := by
  induction steps generalizing p q r s with
  | nil => exact same
  | cons k ks ih =>
    apply ih
    rw [advance_difference, advance_difference, same]

/-- With the same source at both readouts, even differential observables
joining two distinct commissioned paths eliminate the static field offset. -/
theorem differential_read (x y : E × B) (g : E) :
    (shifted g x).1 - (shifted g y).1 = x.1 - y.1 ∧
    (shifted g x).2 - (shifted g y).2 = x.2 - y.2 := by
  simp [shifted]

theorem star_storage : ((-1 : ℚ)^2 + (-1)^2 + (-1)^2) / 2 = 3/2 := by norm_num

theorem disjoint_energy {ι : Type*} (edges : Finset ι) (a b : ι → ℚ)
    (disjoint : ∀ i ∈ edges, a i * b i = 0) :
    (∑ i ∈ edges, (a i + b i)^2 / 2) =
    (∑ i ∈ edges, (a i)^2 / 2) + (∑ i ∈ edges, (b i)^2 / 2) := by
  rw [← Finset.sum_add_distrib]
  apply Finset.sum_congr rfl
  intro i hi
  nlinarith [disjoint i hi]

/-- Equal interaction energies at r and 2r cannot realize -k/r for k>0
by adding one common reference energy. Radius here is a hypothesis. -/
theorem equal_pair_energy_excludes_inverse_radius (r k u : ℝ) (hr : 0 < r)
    (same : u - k/r = u - k/(2*r)) : k = 0 := by
  field_simp [ne_of_gt hr] at same
  nlinarith

/-- On the static spherical GEM branch, the independently normalized
mass flux fixes the sign and the value even without a release measurement. -/
theorem radial_gem (r g mass accel : ℝ) (hr : 0 < r)
    (flux : 4 * Real.pi * r^2 * accel = -(4 * Real.pi * g * mass)) :
    accel = -(g * mass) / r^2 := by
  apply (eq_div_iff (ne_of_gt (sq_pos_of_pos hr))).mpr
  have h : (4 * Real.pi) * (accel*r^2 + g*mass) = 0 := by
    linear_combination flux
  have hz := (mul_eq_zero.mp h).resolve_left (by positivity)
  linarith

/-- At first order the lapse reads x and the null optical index reads
(1+gamma)x. The displayed remainders are exact polynomials. -/
theorem lapse_remainder (x : ℝ) : (1-x)^2-(1-2*x) = x^2 := by ring

theorem optical_index_remainder (x gamma : ℝ) :
    (1-2*x)*(1+(1+gamma)*x)^2-(1+2*gamma*x) =
      x^2*((1+gamma)^2-4*(1+gamma)-2*(1+gamma)^2*x) := by ring

assert_no_sorry equal_tag_contrast
assert_no_sorry radial_gem
assert_no_sorry lapse_remainder
assert_no_sorry optical_index_remainder
assert_no_sorry curl_free_route
assert_no_sorry differential_read
assert_no_sorry disjoint_energy
assert_no_sorry equal_pair_energy_excludes_inverse_radius

end OPH.ReciprocalSeam.NeutralFieldSource
