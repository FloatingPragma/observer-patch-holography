import Mathlib.Tactic
import Mathlib.Util.AssertNoSorry

namespace MV.TaggedVolume

/-- For the given four orthogonal registration words, the comparison
minus probability is half the probability of distinct lines. -/
theorem source_sign_recovers (m : ℝ) : 1 - 2 * ((1-m)/2) = m := by ring

/-- Each distinct signed pair has one-half reduced purity and zero duplicate
occupancy. The identical signed pair has unit purity. -/
theorem source_purity_recovers (m : ℝ) :
    1 - 4 * (m*(1-1)/2 + (1-m)*(1-(1:ℝ)/2)/2) = m := by ring

/-- Equal local marginals give this sign-forgotten mixture irrespective of t. -/
theorem sign_forgotten (t : ℝ) :
    (((4/9+t)+(2/9-t))/2 = (1:ℝ)/3) ∧
    (((4/9+t)/2+(2/9-t)+(1/9+t)/2) = (1:ℝ)/2) ∧
    (((2/9-t)+(1/9+t))/2 = (1:ℝ)/6) ∧
    ((1/3:ℝ)^2+(1/2:ℝ)^2+(1/6:ℝ)^2=7/18) := by
  refine ⟨?_,?_,?_,?_⟩ <;> ring

/-- A unitary transports the tagged stock with its arbitrary reference.
Writing a trace as an abstract tracial functional permits the same finite
identity in either triplet and for arbitrary label dimension. -/
theorem unitary_purity {R S : Type*} [Monoid R] (tr : R → S)
    (cyclic : ∀ x y, tr (x*y) = tr (y*x)) (u v r : R) (inv : v*u=1) :
    tr ((u*r*v)*(u*r*v)) = tr (r*r) := by
  have h : (u*r*v)*(u*r*v) = u*((r*r)*v) := by
    calc
      _ = u*(r*(v*u)*r)*v := by simp only [mul_assoc]
      _ = _ := by simp [inv,mul_assoc]
  rw [h, cyclic u ((r*r)*v)]
  simp [mul_assoc,inv]

/-- The physically paid heat responses are affine in the initial mixture,
although their single-word values arise from nonlinear observed purities. -/
theorem differential_work (lowP highP pureWork otherWork : ℝ) :
    (highP*pureWork+(1-highP)*otherWork) -
    (lowP*pureWork+(1-lowP)*otherWork) =
    (highP-lowP)*(pureWork-otherWork) := by ring

/-- The clipped AA/BB/AB booking formula evaluates to these two exact
zero-port-charge activation rates for a half-polarized opposing host. -/
theorem site_rates :
    ((1-((1-(1:ℝ))/2)*((1-(1:ℝ)/2)/2))/2 = 1/2) ∧
    ((1-((1-(1:ℝ)/2)/2)*((1-(1:ℝ)/2)/2))/2 = 15/32) := by norm_num

/-- On an unlimited first-arrival native link let x=1-cos(gamma).
Expected polarized host heating is a positive common factor times
a*(1+2a)/(1+2*a*(1+a)*x). This is its strict ordering. -/
theorem hotter_link {a b x : ℝ} (hb : 0 ≤ b) (ha : b < a) (hx : 0 ≤ x) :
    b*(1+2*b)/(1+2*b*(1+b)*x) < a*(1+2*a)/(1+2*a*(1+a)*x) := by
  have aa : 0 ≤ a := le_trans hb ha.le
  have da : 0 < 1+2*a*(1+a)*x := by positivity
  have db : 0 < 1+2*b*(1+b)*x := by positivity
  rw [div_lt_div_iff₀ db da]
  have cert : a*(1+2*a)*(1+2*b*(1+b)*x) - b*(1+2*b)*(1+2*a*(1+a)*x) =
    (a-b)*(1+2*a+2*b+2*x*a*b) := by ring
  have h : 0 < (a-b)*(1+2*a+2*b+2*x*a*b) := by
    exact mul_pos (sub_pos.mpr ha) (by positivity)
  linarith only [h,cert]

/-- Every exposed edge has the negative high-minus-low differential if the
pure-word fraction falls and the pure-word exposure physically heats more. -/
theorem negative_paid_response {l h u w : ℝ} (source : h < l) (paid : w < u) :
    (h*u+(1-h)*w)-(l*u+(1-l)*w) < 0 := by
  rw [differential_work l h u w]
  exact mul_neg_of_neg_of_pos (sub_neg.mpr source) (sub_pos.mpr paid)

theorem closed_itinerary {D : Type*} (energy : D → ℝ) (start finish : D)
    (sameRecord : start=finish) : energy finish - energy start = 0 := by simp [sameRecord]

noncomputable def squaredDist {ι : Type*} [Fintype ι] (x y : ι → ℝ) : ℝ :=
  ∑ i, (x i-y i)^2

/-- In any finite Euclidean dimension three marked ends cannot all sit at
distance one from the same hub while all three end-to-end distances are two. -/
theorem euclidean_fork {ι : Type*} [Fintype ι] (a b c hub : ι → ℝ) :
    squaredDist a b + squaredDist a c + squaredDist b c ≤
      3*(squaredDist a hub + squaredDist b hub + squaredDist c hub) := by
  have ident : 3*(squaredDist a hub+squaredDist b hub+squaredDist c hub) -
      (squaredDist a b+squaredDist a c+squaredDist b c) =
      ∑ i, (a i+b i+c i-3*hub i)^2 := by
    unfold squaredDist
    calc
      _ = ∑ i, (3*((a i-hub i)^2+(b i-hub i)^2+(c i-hub i)^2) -
              ((a i-b i)^2+(a i-c i)^2+(b i-c i)^2)) := by
                simp only [Finset.sum_sub_distrib, ← Finset.mul_sum, Finset.sum_add_distrib]
      _ = _ := by apply Finset.sum_congr rfl; intro i _; ring
  have h : 0 ≤ ∑ i, (a i+b i+c i-3*hub i)^2 := Finset.sum_nonneg (fun _ _ => sq_nonneg _)
  linarith only [ident,h]

assert_no_sorry source_sign_recovers
assert_no_sorry source_purity_recovers
assert_no_sorry sign_forgotten
assert_no_sorry unitary_purity
assert_no_sorry differential_work
assert_no_sorry site_rates
assert_no_sorry hotter_link
assert_no_sorry negative_paid_response
assert_no_sorry closed_itinerary
assert_no_sorry euclidean_fork

end MV.TaggedVolume

