import Pole

/-! Finite contractions in the two reversed preparations. The Ricci
    transformation and matching of the clock readings are explicit inputs. -/

namespace V5Common.Reversal
open OPH.EinsteinBranch
noncomputable section

def trace (S : Mat 3) : ℝ := - S 0 0 + S 1 1 + S 2 2 + S 3 3

def trace7 (u : Fin 10 → ℝ) : ℝ :=
  (8/9)*(u 1 + u 2 + u 3 + u 4 + u 5 + u 6) - (28/3)*u 0

theorem trace7_eq (S : Mat 3) :
    trace7 (fun i => quadOf S (Window.directions i)) = trace S := by
  simp [trace7, trace, Window.directions, quadOf, bilinOf, Fin.sum_univ_succ]
  ring

/-- For the same ten pairs, the even comparisons give the canonical
    Einstein equation and seven odd comparisons give the scalar equation. -/
theorem equations (R T O : Mat 3) (p m h : Fin 10 → ℝ) (wave force : ℝ)
    (symR : ∀ i j, R i j = R j i) (symT : ∀ i j, T i j = T j i)
    (even : ∀ i, (p i + m i)/2 = quadOf R (Window.directions i) + h i)
    (odd : ∀ i, (p i - m i)/2 = quadOf O (Window.directions i))
    (geometry : trace O = (3/2)*wave)
    (observed : ∀ i, (p i + m i)/2 = quadOf T (Window.directions i) + h i)
    (profile : (2/3)*trace7 (fun i => (p i - m i)/2) = force) :
    R = T ∧ wave = force := by
  constructor
  · let A : Mat 3 := fun i j => R i j - 1*T i j
    have hs : ∀ i j, A i j = A j i := by
      intro i j
      unfold A
      rw [symR i j, symT i j]
    have hq : ∀ i, |quadOf A (Window.directions i)| ≤ 0 := by
      intro i
      have e : quadOf R (Window.directions i) = quadOf T (Window.directions i) :=
        add_right_cancel ((even i).symm.trans (observed i))
      unfold A
      rw [quadOf_sub_smul, one_mul, e, sub_self, abs_zero]
    funext i j
    have b := Window.bound A hs 0 le_rfl hq i j
    rw [mul_zero] at b
    simpa only [A, one_mul] using sub_eq_zero.mp (abs_nonpos_iff.mp b)
  · have o : (fun i => (p i - m i)/2) =
        (fun i => quadOf O (Window.directions i)) := funext odd
    rw [o, trace7_eq, geometry] at profile
    linarith

assert_no_sorry trace7_eq
assert_no_sorry equations
#print axioms trace7_eq
#print axioms equations
end
end V5Common.Reversal
