import Mathlib.Analysis.SpecialFunctions.Exp
import Mathlib.Tactic

/-!
# Clock drift of two prompt returns from the same comoving beacon

On a spatially flat patch with scale factor exp(Hτ), integrating the radial null
equation for a prompt round trip gives the same comoving flight integral on every
launch. Its value after multiplication by H is the expression in 'flight'.
Here launch times and durations use the same central proper clock. The theorem
proves its finite inference and takes the geometric identification as input.
-/
namespace OPH.ComovingEcho

open Real

noncomputable def flight (h launch duration : ℝ) :=
  exp (-h * launch) * (1 - exp (-h * duration))

theorem echo_scale_ratio {h u v d e : ℝ} (hh : 0 < h) (hd : 0 < d)
    (same : flight h u d = flight h v e) :
    exp (h * (v - u)) = (1 - exp (-h * e)) / (1 - exp (-h * d)) := by
  have small : exp (-h * d) < 1 := Real.exp_lt_one_iff.mpr (by nlinarith)
  apply (eq_div_iff (ne_of_gt (sub_pos.mpr small))).mpr
  have factor : exp (h * (v-u)) * exp (-h*v) = exp (-h*u) := by
    rw [← Real.exp_add]; congr 1; ring
  apply mul_left_cancel₀ (ne_of_gt (Real.exp_pos (-h*v)))
  calc
    exp (-h*v) * (exp (h*(v-u)) * (1-exp (-h*d))) =
        (exp (h*(v-u)) * exp (-h*v)) * (1-exp (-h*d)) := by ring
    _ = exp (-h*u) * (1-exp (-h*d)) := by rw [factor]
    _ = exp (-h*v) * (1-exp (-h*e)) := same

theorem later_echo_longer {h u v d e : ℝ} (hh : 0 < h) (hd : 0 < d) (later : u < v)
    (same : flight h u d = flight h v e) : d < e := by
  have ratio := echo_scale_ratio hh hd same
  have growth : 1 < exp (h*(v-u)) := Real.one_lt_exp_iff.mpr (mul_pos hh (sub_pos.mpr later))
  have den : 0 < 1 - exp (-h*d) := sub_pos.mpr (Real.exp_lt_one_iff.mpr (by nlinarith))
  rw [ratio] at growth
  have larger := (lt_div_iff₀ den).mp growth
  have decrease : exp (-h*e) < exp (-h*d) := by linarith
  have argument := Real.exp_lt_exp.mp decrease
  nlinarith

theorem equal_durations_exclude_positive_rate {h u v d : ℝ} (hd : 0 < d) (later : u < v)
    (same : flight h u d = flight h v d) : ¬ 0 < h := by
  intro hh
  exact (lt_irrefl d) (later_echo_longer hh hd later same)

#print axioms echo_scale_ratio
#print axioms later_echo_longer
#print axioms equal_durations_exclude_positive_rate

end OPH.ComovingEcho
