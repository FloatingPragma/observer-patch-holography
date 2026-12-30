import Mathlib.Data.Real.Archimedean
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! Set c = 1. The input momentum p is positive and collinear with the z axis.
The rest mass m is common to the individual incident and outgoing projectile
of each isolated encounter. The incident energy may change at every event. -/
namespace OPH.VariableBeam

structure Target where
  E : ℝ
  z : ℝ
  positive : 0 < E
  future : 0 < E-z

def Target.minus (t : Target) := t.E-t.z

structure Hit (m : ℝ) (a b : Target) where
  e : ℝ
  p : ℝ
  outE : ℝ
  outZ : ℝ
  forward : 0 < p
  incident : 0 < e
  shell : e^2=p^2+m^2
  outRest : m ≤ outE
  back : outZ ≤ 0
  energy : b.E-a.E=e-outE
  impulse : b.z-a.z=p-outZ

theorem Hit.incoming_minus {m : ℝ} {a b : Target} (h : Hit m a b) (hm : 0 < m) :
    0 < h.e-h.p ∧ h.e-h.p < m := by
  have ep : h.p < h.e := by
    by_contra! no
    nlinarith only [mul_nonneg (sub_nonneg.mpr no) (add_nonneg h.forward.le h.incident.le),
      h.shell, sq_pos_of_pos hm]
  have small : h.e < h.p+m := by
    by_contra! no
    nlinarith only [mul_nonneg (sub_nonneg.mpr no)
      (add_nonneg h.incident.le (add_nonneg h.forward.le hm.le)),h.shell,mul_pos h.forward hm]
  exact ⟨sub_pos.mpr ep, by linarith only [small]⟩

/-- Even a lateral output spends minus budget and increases forward recoil. -/
theorem Hit.monotone {m : ℝ} {a b : Target} (h : Hit m a b) (hm : 0 < m) :
    a.z < b.z ∧ b.minus < a.minus := by
  obtain ⟨_, less⟩ := h.incoming_minus hm
  unfold Target.minus
  constructor <;> linarith only [h.forward,h.back,h.impulse,h.energy,h.outRest,less]

theorem Hit.speed_floor {m v : ℝ} {a b : Target} (h : Hit m a b) (hm : 0 < m)
    (hv : 0 < v) (sub : v < 1) (before : v*a.E ≤ a.z) : v*b.E ≤ b.z := by
  obtain ⟨dz, down⟩ := h.monotone hm
  unfold Target.minus at down
  nlinarith only [before, mul_nonneg hv.le (sub_nonneg.mpr down.le),
    mul_nonneg (sub_nonneg.mpr sub.le) (sub_nonneg.mpr dz.le)]

/-- On an exact reversal the target's transverse momentum is unchanged, so
its massive shell has b.E²-b.z² = a.E²-a.z². -/
theorem Hit.reversal_cost {m v : ℝ} {a b : Target} (h : Hit m a b) (hm : 0 < m)
    (hv : 0 < v) (sub : v < 1) (start : 0 < a.E) (finish : 0 < b.E)
    (before : v*a.E ≤ a.z) (strictBack : h.outZ < 0)
    (transverse : b.E^2-a.E^2=b.z^2-a.z^2) :
    2*m*v < (1+v)*(a.minus-b.minus) := by
  have after := h.speed_floor hm hv sub before
  have dz : 0 < b.z-a.z := by linarith only [h.impulse,h.forward,strictBack]
  have slope : v*(b.z-a.z) ≤ b.E-a.E := by
    have weighted := mul_le_mul_of_nonneg_right (add_le_add before after) dz.le
    have mult : (v*(b.z-a.z))*(a.E+b.E) ≤ (b.E-a.E)*(a.E+b.E) := by
      nlinarith only [weighted,transverse]
    exact le_of_mul_le_mul_right mult (add_pos start finish)
  have kinetic : v*h.p < h.e-m := by
    have prod := congrArg (fun y : ℝ => v*y) h.impulse
    change v*(b.z-a.z)=v*(h.p-h.outZ) at prod
    linarith only [slope,h.energy,h.outRest,mul_neg_of_pos_of_neg hv strictBack,prod]
  let u := (h.e-m)/h.p
  have pu : u*h.p=h.e-m := div_mul_cancel₀ _ h.forward.ne'
  have vu : v < u := (lt_div_iff₀ h.forward).mpr kinetic
  have identity : (h.e-h.p)*(1+u)=m*(1-u) := by
    apply (mul_right_cancel₀ h.forward.ne' : _ * h.p = _ * h.p → _)
    linear_combination h.shell + (h.e-h.p+m)*pu
  obtain ⟨light,_⟩ := h.incoming_minus hm
  have gap := mul_pos (add_pos hm light) (sub_pos.mpr vu)
  have lower : 2*m*v < (1+v)*(m-(h.e-h.p)) := by nlinarith only [identity,gap]
  have available : m-(h.e-h.p) ≤ a.minus-b.minus := by
    unfold Target.minus
    linarith only [h.energy,h.impulse,h.back,h.outRest]
  exact lt_of_lt_of_le lower (mul_le_mul_of_nonneg_left available (by positivity))

/-- Price one reversal followed by two side bearings and propagate its speed
floor to the next cycle. The three input energies need not agree. -/
theorem three_hits {m v : ℝ} {a b c d : Target} (r : Hit m a b) (s : Hit m b c)
    (t : Hit m c d) (hm : 0 < m) (hv : 0 < v) (sub : v < 1)
    (start : 0 < a.E) (finish : 0 < b.E) (floor : v*a.E ≤ a.z)
    (strictBack : r.outZ < 0) (transverse : b.E^2-a.E^2=b.z^2-a.z^2) :
    2*m*v + (1+v)*d.minus ≤ (1+v)*a.minus ∧ v*d.E ≤ d.z := by
  have cost := r.reversal_cost hm hv sub start finish floor strictBack transverse
  have sides := le_trans (t.monotone hm).2.le (s.monotone hm).2.le
  have priced := mul_le_mul_of_nonneg_left sides (show 0 ≤ 1+v by positivity)
  constructor
  · linarith only [cost,priced]
  · exact t.speed_floor hm hv sub (s.speed_floor hm hv sub (r.speed_floor hm hv sub floor))

/-- n counts the reversals *after* the first. The first recoil p1 is purely
longitudinal since the target started at rest and that first hit reversed. -/
theorem finite_budget {M m E1 p1 v : ℝ} {n : ℕ} (remaining : ℕ → ℝ)
    (energy : 0 < E1) (first : 0 < p1) (speed : v*E1=p1)
    (shell : (E1-p1)*(E1+p1)=M^2) (opening : remaining 0 ≤ E1-p1)
    (steps : ∀ i < n, 2*m*v+(1+v)*remaining (i+1) ≤ (1+v)*remaining i)
    (survives : 0 < remaining n) : 2*(n:ℝ)*m*p1 < M^2 := by
  have hv : 0 < v := by
    by_contra! no
    linarith only [mul_nonpos_of_nonpos_of_nonneg no energy.le,speed,first]
  have funded : ∀ k ≤ n, (k:ℝ)*(2*m*v)+(1+v)*remaining k ≤ (1+v)*remaining 0 := by
    intro k hk
    induction k with
    | zero => simp
    | succ k ih =>
      have prev := ih (Nat.le_of_succ_le hk)
      have pay := steps k (Nat.lt_of_succ_le hk)
      push_cast
      linarith only [prev,pay]
  have left := funded n le_rfl
  have upper := mul_le_mul_of_nonneg_left opening (show 0 ≤ 1+v by positivity)
  have live : 0 < (1+v)*remaining n := mul_pos (by positivity) survives
  have limit : (n:ℝ)*(2*m*v)<(1+v)*(E1-p1) := by linarith only [left,upper,live]
  have cap := mul_lt_mul_of_pos_right limit energy
  calc
    2*(n:ℝ)*m*p1 = ((n:ℝ)*(2*m*v))*E1 := by rw [← speed]; ring
    _ < ((1+v)*(E1-p1))*E1 := cap
    _ = (E1-p1)*(E1+p1) := by rw [← speed]; ring
    _ = M^2 := shell

/-- End-to-end finite test. The first reversal produced f, the following
two side hits close the first cycle, then z i, r i, s i, z (i+1) are the
four successive target cuts of an additional cycle. No cross-cycle equality
of projectile energies, speeds, target momenta or transverse momenta is used. -/
theorem variable_energies {M m : ℝ} {n : ℕ} {f g : Target}
    (z r s : ℕ → Target) (mass : 0 < m) (first : 0 < f.z)
    (shell : (f.E-f.z)*(f.E+f.z)=M^2)
    (sideOne : Hit m f g) (sideTwo : Hit m g (z 0))
    (rev : ∀ i < n, Hit m (z i) (r i)) (left : ∀ i < n, Hit m (r i) (s i))
    (right : ∀ i < n, Hit m (s i) (z (i+1)))
    (back : ∀ i (hi : i < n), (rev i hi).outZ < 0)
    (elastic : ∀ i < n, (r i).E^2-(z i).E^2=(r i).z^2-(z i).z^2) :
    2*(n:ℝ)*m*f.z < M^2 := by
  let v := f.z/f.E
  have hv : 0 < v := div_pos first f.positive
  have speed : v*f.E = f.z := div_mul_cancel₀ _ f.positive.ne'
  have sub : v < 1 := (div_lt_iff₀ f.positive).mpr (by linarith only [f.future])
  have close := sideTwo.speed_floor mass hv sub (sideOne.speed_floor mass hv sub speed.le)
  have floor (i : ℕ) (hi : i ≤ n) : v*(z i).E ≤ (z i).z := by
    induction i with
    | zero => exact close
    | succ j ih =>
      have hj := Nat.lt_of_succ_le hi
      exact (right j hj).speed_floor mass hv sub ((left j hj).speed_floor mass hv sub
        ((rev j hj).speed_floor mass hv sub (ih (Nat.le_of_succ_le hi))))
  apply finite_budget (fun i => (z i).minus) f.positive first speed shell
  · exact le_trans (sideTwo.monotone mass).2.le (sideOne.monotone mass).2.le
  · intro i hi
    exact (three_hits (rev i hi) (left i hi) (right i hi) mass hv sub (z i).positive
      (r i).positive (floor i hi.le) (back i hi) (elastic i hi)).1
  · exact (z n).future

/-- A fixed first recoil and projectile mass cannot fit every finite prefix. -/
theorem no_unbounded_run {M m p1 : ℝ} (mass : 0 < m) (first : 0 < p1)
    (bounds : ∀ n : ℕ, 2*(n:ℝ)*m*p1 < M^2) : False := by
  have den : 0 < 2*m*p1 := by positivity
  obtain ⟨n, hn⟩ := exists_nat_gt (M^2/(2*m*p1))
  have above := (div_lt_iff₀ den).mp hn
  linarith only [above,bounds n]

/-- Remove the longitudinal-plus component U using the massive shell
UV ≥ M². A nonzero transverse target momentum also obeys that inequality. -/
theorem mobius_envelope {m M U V : ℝ} (hm : 0 < m) (moving : m < V)
    (rest : V ≤ M) (shell : M^2 ≤ U*V) :
    (V-m)*U/(U-m) ≤ (V-m)*M^2/(M^2-m*V) := by
  have vpos := hm.trans moving
  have mM := moving.trans_le rest
  have posM := hm.trans mM
  have bounded : 0 < M^2-m*V := by
    nlinarith only [mul_pos (sub_pos.mpr mM) posM, mul_nonneg hm.le (sub_nonneg.mpr rest)]
  have mu : m < U := by
    by_contra! no
    nlinarith only [mul_le_mul_of_nonneg_right no vpos.le,shell,bounded]
  apply (div_le_div_iff₀ (sub_pos.mpr mu) bounded).2
  nlinarith only [mul_nonneg (mul_nonneg (sub_nonneg.mpr moving.le) hm.le)
    (sub_nonneg.mpr shell)]

/-- One exact reversal amplifies h=(M−V)/(M+V) by more than the displayed
factor. The supplied strict inequality is the shell step for the reversal. -/
theorem mobius_gain {m M U V V' : ℝ} (hm : 0 < m) (moving : m < V)
    (rest : V ≤ M) (shell : M^2 ≤ U*V) (survives : 0 < V')
    (step : V' < (V-m)*U/(U-m)) :
    (M-V)/(M+V)*((M+m)/(M-m)) < (M-V')/(M+V') := by
  have cap := step.trans_le (mobius_envelope hm moving rest shell)
  have mM := moving.trans_le rest
  have posM := hm.trans mM
  have bounded : 0 < M^2-m*V := by
    nlinarith only [mul_pos (sub_pos.mpr mM) posM, mul_nonneg hm.le (sub_nonneg.mpr rest)]
  have cross := (lt_div_iff₀ bounded).mp cap
  rw [div_mul_div_comm]
  apply (div_lt_div_iff₀ (mul_pos (add_pos posM (hm.trans moving)) (sub_pos.mpr mM))
    (add_pos posM survives)).2
  nlinarith only [cross]

/-- If two distinct elastic roots have been found, their product is fixed.
The leading coefficient need not be divided out at this step. -/
theorem distinct_root_product {A B C m x s : ℝ} (distinct : s ≠ x)
    (hx : B*x^2-C*x+A*m^2=0) (hs : B*s^2-C*s+A*m^2=0) :
    B*x*s=A*m^2 := by
  have factor : (s-x)*(B*x*s-A*m^2)=0 := by
    linear_combination x*hs - s*hx
  exact sub_eq_zero.mp ((mul_eq_zero.mp factor).resolve_left (sub_ne_zero.mpr distinct))

end OPH.VariableBeam
