import Flux
import Journal

/-! Current at each interior station and the first-disclosure entropy.
A finite geometric quadrature and matched marginals are separate hypotheses. -/

namespace V5Common.Balance
open Real
noncomputable section

/-- For a stopped path g indicates the side containing the launch.
    For a radial partition g can instead denote the remaining cut weight. -/
theorem telescope (g : ℕ → ℝ) (n : ℕ) (stop : g n = 0) :
    ∑ j ∈ Finset.range n, (g j - g (j+1)) = g 0 := by
  have s := Finset.sum_range_sub g n
  simp only [stop, Finset.sum_sub_distrib] at s ⊢
  linarith

/-- A source at node z contributes on all outward edges from z up to the rim. -/
theorem tail (g : ℕ → ℝ) (z n : ℕ) (hz : z ≤ n) (rim : g n = 0) :
    ∑ j ∈ Finset.range n, (g j - g (j+1)) * (if z ≤ j then 1 else 0) = g z := by
  have tel := telescope (fun j => g (max z j)) n (by simpa [max_eq_right hz])
  simp only [Nat.max_zero] at tel
  refine Eq.trans ?_ tel
  apply Finset.sum_congr rfl
  intro j _
  by_cases h : z ≤ j
  · simp [h, max_eq_right (Nat.le_succ_of_le h)]
  · have lt : j < z := Nat.lt_of_not_ge h
    have le : j + 1 ≤ z := lt
    simp [h, max_eq_left le, max_eq_left (Nat.le_of_lt lt)]

/-- Signed pre-stop visits V, stationary weights p, and the two
    opposite transition probabilities q on a single edge. -/
structure Edge where
  x : ℝ
  p₀ : ℝ
  p₁ : ℝ
  q₀ : ℝ
  q₁ : ℝ
  V₀ : ℝ
  V₁ : ℝ
  H₀ : ℝ
  H₁ : ℝ

def net (e : Edge) : ℝ := e.V₀*e.q₀ - e.V₁*e.q₁

def slope (θ : ℝ) (e : Edge) : ℝ :=
  (e.H₀-e.H₁)/(Flux.potential (e.x+θ) - Flux.potential e.x)

structure Calibrated (n θ l k T : ℝ) (e : Edge) : Prop where
  lo : 0 < e.x
  hi : e.x + θ < π
  out : Flux.conductance n l e.x (e.x+θ) = e.p₀*e.q₀
  back : Flux.conductance n l e.x (e.x+θ) = e.p₁*e.q₁
  left : e.p₀*e.H₀ = e.V₀/(k*T)
  right : e.p₁*e.H₁ = e.V₁/(k*T)

variable {n θ l k T : ℝ}

theorem current {e : Edge} (h : Calibrated n θ l k T e) :
    Flux.conductance n l e.x (e.x+θ) * (e.H₀-e.H₁) = net e / (k*T) := by
  calc
    _ = (e.p₀*e.H₀)*e.q₀ - (e.p₁*e.H₁)*e.q₁ := by
      rw [mul_sub, h.back]
      have bal := h.out.symm.trans h.back
      rw [mul_right_comm e.p₀ e.H₀, mul_right_comm e.p₁ e.H₁, bal]
    _ = _ := by rw [h.left, h.right, net]; ring

theorem gradient {e : Edge} (grid : n*θ = π) (step : 0 < θ)
    (eigen : l = (1+cos θ)/2) (life : T = 1/(1-l)) (action : k = π/4)
    (h : Calibrated n θ l k T e) :
    slope θ e = (sin θ/θ) * net e := by
  rw [mul_comm]
  exact (Flux.drop grid step h.lo h.hi eigen life action (current h)).2

variable {ι κ ε : Type} [Fintype ι] [Fintype κ] [Fintype ε]

/-- The incidence sum can be checked with arbitrary signed source changes. -/
theorem cut (E : ε → Edge) (w : ε → ℝ) (I : ε → ι → ℝ) (b v : ι → ℝ)
    (crossing : ∀ e, net (E e) = ∑ i, I e i * v i)
    (kernel : ∀ i, ∑ e, w e * I e i = b i)
    (response : ∀ e, slope θ (E e) = (sin θ/θ) * net (E e)) :
    ∑ e, w e * slope θ (E e) = (sin θ/θ) * ∑ i, b i * v i := by
  simp_rw [response, crossing]
  simp only [Finset.mul_sum]
  rw [Finset.sum_comm]
  apply Finset.sum_congr rfl
  intro i _
  rw [← kernel i, Finset.sum_mul, Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro e _
  ring

/-- The entropy is differentiated on the public prefix itself.
    The area comparison is conditional on the stated geometric quadrature. -/
theorem matched (E : ε → Edge) (w : ε → ℝ) (I : ε → ι → ℝ)
    (v freq b : ι → ℝ) (C c : ℝ) (m : κ → ℝ) (a : κ → ι → ℝ)
    (grid : n*θ = π) (step : 0 < θ)
    (eigen : l = (1+cos θ)/2) (life : T = 1/(1-l)) (action : k = π/4)
    (cal : ∀ e, Calibrated n θ l k T (E e))
    (crossing : ∀ e, net (E e) = ∑ i, I e i * v i)
    (kernel : ∀ i, ∑ e, w e * I e i = b i)
    (geometry : C = ∑ e, w e * slope θ (E e))
    (mass : ∀ j, ∑ i, a j i = 1)
    (marginal : ∀ i, ∑ j, m j * a j i = freq i * b i)
    {p : ι → ℝ → ℝ} {d : ι → ℝ} (ref : ∀ i, p i 0 = 1/2)
    (dp : ∀ i, HasDerivAt (p i) (d i) 0) (signed : ∀ i, v i = freq i * d i) :
    C * log 2 = (sin θ/θ) *
      deriv (fun t => Journal.entropy c m a (fun i => p i t)) 0 := by
  have geom := cut E w I b v crossing kernel
    (fun e => gradient grid step eigen life action (cal e))
  have report := Journal.prefix_rate c m a freq b mass marginal ref dp
  rw [geometry, geom, report.deriv]
  have weight (i : ι) : b i * v i = freq i * (b i * d i) := by
    rw [signed]
    ring
  simp_rw [weight]
  ring

assert_no_sorry telescope
assert_no_sorry tail
assert_no_sorry current
assert_no_sorry gradient
assert_no_sorry cut
assert_no_sorry matched
#print axioms matched

end
end V5Common.Balance
