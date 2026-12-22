import Mathlib.Combinatorics.SimpleGraph.LapMatrix
import Mathlib.Tactic

namespace OPH.MamenasVisser.ReturnLegField

open Matrix
open scoped BigOperators

variable {ι : Type*} [Fintype ι] [DecidableEq ι]

/-- The return clock counts a home-incident booking with mean d/K per
global step, including the final step. Its expectation of the next reading is
h - Lh/(2K). The marked transition is lazy even when the port is incident. -/
theorem home_first_step {K d h Lh : ℝ} (booked : K ≠ 0)
    (first : h = d/K + (h-Lh/(2*K))) : Lh=2*d := by
  field_simp [booked] at first
  linarith

/-- Connectedness of the actual finite graph suffices for uniqueness of a
grounded first-passage solve. The value of the Laplacian at home is free. -/
theorem grounded_unique (G : SimpleGraph ι) [DecidableRel G.Adj] (conn : G.Connected)
    (s : ι) (u v : ι → ℝ) (ground : u s=v s)
    (off : ∀ x, x≠s → (G.lapMatrix ℝ *ᵥ u) x=(G.lapMatrix ℝ *ᵥ v) x) :
    u=v := by
  let w := u-v
  have atHome : w s=0 := by simp [w,ground]
  have atOthers (x : ι) (h : x≠s) : (G.lapMatrix ℝ *ᵥ w) x=0 := by
    simp [w, Matrix.mulVec_sub, off x h]
  have energy : Matrix.toLinearMap₂' ℝ (G.lapMatrix ℝ) w w = 0 := by
    rw [Matrix.toLinearMap₂'_apply']
    apply Finset.sum_eq_zero
    intro x _
    by_cases h : x=s
    · subst x; simp [atHome]
    · simp [atOthers x h]
  have constant := (G.lapMatrix_toLinearMap₂'_apply'_eq_zero_iff_forall_reachable w).mp energy
  funext x
  have hx := constant x s (conn.preconnected x s)
  rw [atHome] at hx
  exact sub_eq_zero.mp hx

private theorem lap_drop (G : SimpleGraph ι) [DecidableRel G.Adj] (s x : ι)
    (v : ι → ℝ) (C : ℝ) :
    (G.lapMatrix ℝ *ᵥ fun y => C*(v s-v y)) x = -C*(G.lapMatrix ℝ *ᵥ v) x := by
  have eq : (fun y => C*(v s-v y)) = (C*v s) • (fun _ : ι => (1:ℝ)) - C • v := by
    funext i; simp; ring
  rw [eq,Matrix.mulVec_sub,Matrix.mulVec_smul,Matrix.mulVec_smul,G.lapMatrix_mulVec_const_eq_zero]
  simp

/-- Once the native clock and the meter have the same Poisson generator, their
conversion is fixed, including the home-degree factor. N is the port count
in the observed uniform reference; its nonzero value suffices algebraically. -/
theorem return_time_potential (G : SimpleGraph ι) [DecidableRel G.Adj]
    (conn : G.Connected) (s : ι) (v h : ι → ℝ) (d N : ℝ) (hN : N≠0)
    (ground : h s=0) (time : ∀ x, x≠s → (G.lapMatrix ℝ *ᵥ h) x=2*d)
    (field : ∀ x, x≠s → (G.lapMatrix ℝ *ᵥ v) x= -(1/N)) :
    ∀ x, h x=2*d*N*(v s-v x) := by
  have eq : h=(fun y => 2*d*N*(v s-v y)) := by
    apply grounded_unique G conn s
    · simp [ground]
    · intro x off
      rw [time x off,lap_drop,field x off]
      field_simp [hN]
  intro x; exact congrFun eq x

omit [DecidableEq ι] in
/-- Arbitrary normalized cohorts, including uniform shells. Both readings
are in one pre-calibrated chart and there is no fitted strength or gauge. -/
theorem shell_drop (s : ι) (v h a b : ι → ℝ) (C : ℝ) (nonzero : C≠0)
    (unitA : ∑ i, a i=1) (unitB : ∑ i, b i=1)
    (attached : ∀ i, h i=C*(v s-v i)) :
    (∑ i, a i*v i) - (∑ i,b i*v i) =
      ((∑ i,b i*h i)-(∑ i,a i*h i))/C := by
  have mean (w : ι → ℝ) (normal : ∑ i,w i=1) :
      (∑ i,w i*h i)=C*(v s-∑ i,w i*v i) := by
    calc
      _ = ∑ i, ((C*v s)*w i - C*(w i*v i)) := by
        apply Finset.sum_congr rfl; intro i _; rw [attached i]; ring
      _ = _ := by rw [Finset.sum_sub_distrib,← Finset.mul_sum,← Finset.mul_sum,normal]; ring
  rw [mean a unitA,mean b unitB]
  field_simp [nonzero]
  ring

/-- In the earlier voltmeter, two independent native Ramsey standards fix a
common gain and idle baseline. The source-minus-uniform subtraction and its
declared T/(2K) unit give precisely the integrated native marker response. -/
theorem calibrated_meter {on blank idle gain p unif T K : ℝ} (resolved : gain≠0)
    (signal : on=idle+gain*p) (reference : blank=idle+gain*unif) :
    (T/(2*K))*((on-blank)/gain) = (T/(2*K))*(p-unif) := by
  rw [signal,reference]
  congr 1
  apply (div_eq_iff resolved).mpr
  ring

omit [DecidableEq ι] in
/-- Choosing the measured uniform zero gives the absolute stationary voltage
at each port, in the same normalized units as the field differences. -/
theorem uniform_zero_mean_reference (home x : ι) (v h w : ι → ℝ) (C : ℝ)
    (nonzero : C≠0) (unitW : ∑ i,w i=1) (zeroV : (∑ i,w i*v i)=0)
    (attached : ∀ i,h i=C*(v home-v i)) :
    v x = ((∑ i,w i*h i)-h x)/C := by
  classical
  let a : ι → ℝ := fun i => if i=x then 1 else 0
  have unitPoint : (∑ i,a i)=1 := by simp [a]
  have hh := shell_drop home v h a w C nonzero unitPoint unitW attached
  simpa [a,ite_mul,zeroV] using hh

section
omit [Fintype ι] [DecidableEq ι]

/-- An exactly calibrated native Markov step P applied to H can be telescoped
at every finite age T. No mixing or stationarity approximation occurs here. -/
theorem finite_response (P : Module.End ℝ (ι → ℝ)) (h b : ι → ℝ) (c : ℝ)
    (step : P h - h = c • b) (T : ℕ) :
    (P^T) h-h = c • ∑ t ∈ Finset.range T, (P^t) b := by
  induction T with
  | zero => simp
  | succ T ih =>
    calc
      _ = (P^T) (P h - h) + ((P^T) h-h) := by
        rw [pow_succ,Module.End.mul_apply,map_sub]
        abel
      _ = _ := by rw [step,map_smul,ih,Finset.sum_range_succ,smul_add]; abel

/-- q is the actual point-minus-uniform source and tau=1/(2K) is one offer's
field unit. The operator fixes the constant home field, and the measured
stationary voltage obeys (I-P)v=tau*q. Their relation to h fixes the absolute
finite-age voltmeter with C=2*d*N, even at T=0 and before mixing. -/
theorem finite_age_absolute (P : Module.End ℝ (ι → ℝ)) (s : ι)
    (h v q : ι → ℝ) (C tau : ℝ)
    (attached : h = C • ((fun _ => v s)-v))
    (markov : P (fun _ : ι => v s) = (fun _ => v s))
    (source : v-P v=tau • q) (T : ℕ) :
    (P^T) h-h = C • (tau • ∑ t ∈ Finset.range T,(P^t) q) := by
  have step : P h-h=(C*tau) • q := by
    calc
      _ = C • (v-P v) := by
        rw [attached,map_smul,map_sub,markov]
        ext i; simp; ring
      _ = _ := by rw [source,smul_smul]
  rw [finite_response P h q (C*tau) step T,smul_smul]

end

end OPH.MamenasVisser.ReturnLegField
