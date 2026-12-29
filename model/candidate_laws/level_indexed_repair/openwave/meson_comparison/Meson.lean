import Mathlib.Data.Real.Basic
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace OPH.MesonComparison

/-- Light-cone energy-momentum balance at one collinear two-body vertex.
    A,B,P are the positive longitudinal Doppler factors of two products and parent.
    The second equality multiplies the minus balance by P*A*B. -/
theorem vertex {A B P m s M : ℝ}
    (plus : M*P = m*A+s*B) (minus : M*A*B = P*(m*B+s*A)) :
    m*B*(A^2-P^2)=s*A*(P^2-B^2) := by
  linear_combination P*minus - A*B*plus

theorem ratio {A B P m s : ℝ} (balance : m*B*(A^2-P^2)=s*A*(P^2-B^2)) :
    m^2*B^2*(A^2-P^2)^2=s^2*A^2*(P^2-B^2)^2 := by
  calc
    _ = (m*B*(A^2-P^2))^2 := by ring
    _ = (s*A*(P^2-B^2))^2 := by rw [balance]
    _ = _ := by ring

/-- A common rapidity change of the laboratory cancels without fixing a rest
    frame. Products are indexed by their independently identified tracks. -/
theorem common_scale (c p x y : ℝ) :
    (c*x)*((c*p)-(c*y))^2 = c^3*(x*(p-y)^2) ∧
    (c*y)*((c*x)-(c*p))^2 = c^3*(y*(x-p)^2) := by
  constructor <;> ring

theorem equal_mass {A B P m s : ℝ} (hA : 0<A) (hB : 0<B) (hm : 0<m)
    (different : A≠B) (balance : m*B*(A^2-P^2)=s*A*(P^2-B^2)) :
    m=s ↔ A*B=P^2 := by
  constructor
  · intro same
    rw [← same] at balance
    have cancel : (m*(A+B))*(A*B-P^2)=0 := by linear_combination balance
    have factor := mul_pos hm (add_pos hA hB)
    exact sub_eq_zero.mp ((mul_eq_zero.mp cancel).resolve_left (ne_of_gt factor))
  · intro same
    rw [← same] at balance
    have cancel : (m-s)*(A*B*(A-B))=0 := by linear_combination balance
    have nonzero := mul_ne_zero (mul_ne_zero (ne_of_gt hA) (ne_of_gt hB)) (sub_ne_zero.mpr different)
    exact sub_eq_zero.mp ((mul_eq_zero.mp cancel).resolve_right nonzero)

/-- Giving the parent an extra co-moving invisible product of mass u leaves
    every velocity unchanged. An independent energy/mass measurement tests it. -/
theorem missing_comoving {A B P m s M : ℝ} (u : ℝ)
    (plus : M*P = m*A+s*B) (minus : M*A*B = P*(m*B+s*A)) :
    (M+u)*P = m*A+s*B+u*P ∧
    (M+u)*A*B = P*(m*B+s*A)+u*A*B := by
  constructor <;> linarith only [plus, minus]

/-- Start with an independently measured parent (H,K), positive Doppler
    factors A,B, two lower masses, and arbitrary missing components u,v. -/
theorem subtract_measured_floors {H K A B l r e f u v : ℝ}
    (plus : H=(l+e)*A+(r+f)*B+u) (minus : K=(l+e)/A+(r+f)/B+v) :
    H-l*A-r*B=e*A+f*B+u ∧ K-l/A-r/B=e/A+f/B+v := by
  constructor
  · rw [plus]; ring
  · rw [minus, add_div, add_div]; ring

/-- A tagged track has mass floor ell and actual mass ell + e. Subtract the
    floors from both incoming light-cone components to obtain U0,V0.
    Unknown products are allowed with future-causal total u,v. -/
theorem excess_bounds {A B e f U0 V0 u v : ℝ}
    (a : 0<A) (b : 0<B) (he : 0≤e) (hf : 0≤f) (hu : 0≤u) (hv : 0≤v)
    (plus : U0=e*A+f*B+u) (minus : V0=e/A+f/B+v) :
    e ≤ min (U0/A) (A*V0) ∧ f ≤ min (U0/B) (B*V0) ∧ u+v ≤ U0+V0 := by
  have single (s t g h : ℝ) (hg : 0<g) (hh : 0<h) (ht : 0≤t)
      (lp : U0=s*g+t*h+u) (lm : V0=s/g+t/h+v) :
      s ≤ min (U0/g) (g*V0) := by
    apply le_min
    · apply (le_div_iff₀ hg).2
      linarith [mul_nonneg ht hh.le]
    · have bound : s/g ≤ V0 := by linarith [div_nonneg ht hh.le]
      simpa only [mul_comm] using (div_le_iff₀ hg).mp bound
  refine ⟨single e f A B a b hf plus minus, single f e B A b a he ?_ ?_, ?_⟩
  · linarith only [plus]
  · linarith only [minus]
  · linarith [mul_nonneg he a.le, mul_nonneg hf b.le,
              div_nonneg he a.le, div_nonneg hf b.le]

/-- Two zero budgets prove the ground values and exclude positive residual
    energy, allowing unseen products from the start of the argument. -/
theorem zero_budgets {A B e f u v : ℝ}
    (a : 0<A) (b : 0<B) (he : 0≤e) (hf : 0≤f) (hu : 0≤u) (hv : 0≤v)
    (plus : 0=e*A+f*B+u) (minus : 0=e/A+f/B+v) :
    e=0 ∧ f=0 ∧ u=0 ∧ v=0 := by
  obtain ⟨eb,fb,missing⟩ := excess_bounds a b he hf hu hv plus minus
  have ex : e≤0 := by simpa using eb.trans (min_le_left _ _)
  have fx : f≤0 := by simpa using fb.trans (min_le_left _ _)
  exact ⟨le_antisymm ex he, le_antisymm fx hf, by linarith, by linarith⟩

/-- Conservative forward error for a positive Doppler interval [lo,hi]
    and upper bounds Uhi,Vhi for the two budgets. -/
theorem interval_cap {e A lo hi Uhi Vhi : ℝ}
    (he : 0≤e) (hl : 0<lo) (hlo : lo≤A) (hhi : A≤hi) (hv : 0≤Vhi)
    (plus : e*A≤Uhi) (minus : e/A≤Vhi) :
    e ≤ min (Uhi/lo) (hi*Vhi) := by
  apply le_min
  · exact (le_div_iff₀ hl).2 ((mul_le_mul_of_nonneg_left hlo he).trans plus)
  · have bound := (div_le_iff₀ (lt_of_lt_of_le hl hlo)).mp minus
    simpa only [mul_comm] using bound.trans (mul_le_mul_of_nonneg_left hhi hv)

theorem below_next_tagged_mass {e bound gap : ℝ} (cap : e≤bound) (strict : bound<gap)
    (tag : e=0 ∨ gap≤e) : e=0 :=
  tag.resolve_right (not_le.mpr (cap.trans_lt strict))

end OPH.MesonComparison
