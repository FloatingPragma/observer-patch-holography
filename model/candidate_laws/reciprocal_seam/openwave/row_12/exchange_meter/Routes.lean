import Std

namespace ReciprocalSeam.ExchangeMeter

/-- Five sharp letters in the observer's chart. -/
inductive Letter where
  | red | green | blue | upper | lower
  deriving DecidableEq, Repr

open Letter

def total (f : Letter → Int) :=
  f red + f green + f blue + f upper + f lower

/-- At fixed environment entry the signal, if moved, is replaced by one
letter from the environment. Only one diagonal entry survives the trace. -/
def hit (incoming : Letter) (bypass : Int) (probe : Letter) :=
  if probe = incoming then bypass else 0

theorem deletion (x : Letter) (b : Int) :
    total (hit x b) = b := by
  cases x <;> simp [total, hit]

structure Contact where
  incoming : Letter
  bypass : Int

/-- Signed weights allow interference terms or a common rational denominator. -/
def panel (xs : List Contact) (q : Letter) : Int :=
  (xs.map fun x => hit x.incoming x.bypass q).sum

theorem arbitrary_panel (xs : List Contact) :
    total (panel xs) = (xs.map Contact.bypass).sum := by
  induction xs with
  | nil => simp [total, panel]
  | cons x xs ih =>
    have hh := deletion x.incoming x.bypass
    simp only [total, panel, List.map_cons, List.sum_cons] at *
    omega

def response (a b : List Contact) (x : Letter) := panel a x - panel b x

theorem residual (a b : List Contact) :
    total (response a b) = (a.map Contact.bypass).sum - (b.map Contact.bypass).sum := by
  rw [← arbitrary_panel, ← arbitrary_panel]
  unfold total response
  omega

theorem equal_bypass (a b : List Contact) (c e : Int)
    (same : (a.map Contact.bypass).sum = (b.map Contact.bypass).sum)
    (r : response a b red = c) (g : response a b green = c)
    (s : response a b blue = c)
    (u : response a b upper = 0) (l : response a b lower = -e) :
    3*c = e ∧ 3*(2*c) = 2*e ∧ 3*(2*c-e) = -e := by
  have h := residual a b
  unfold total at h
  omega

/-- Exact error budget in units common to the recorded contrasts. -/
theorem calibration_bound (a b : List Contact) (c e d w z : Int)
    (same : ((a.map Contact.bypass).sum - (b.map Contact.bypass).sum).natAbs ≤ z)
    (r : (response a b red - c).natAbs ≤ d)
    (g : (response a b green - c).natAbs ≤ d)
    (s : (response a b blue - c).natAbs ≤ d)
    (u : (response a b upper).natAbs ≤ w)
    (l : (response a b lower + e).natAbs ≤ w) :
    (3*c-e).natAbs ≤ 3*d + 2*w + z := by
  have h := residual a b
  unfold total at h
  omega

/-- Keep both squared strengths. The mean alone has a second solution. -/
theorem resolve (c e : Int) :
    let u := 2*c
    let d := 2*c-e
    (2*u*u+d*d) - (u*u+2*d*d) = e*(4*c-e) := by
  dsimp
  grind

/-- Opposite-charge branches each have the two weak alternatives. -/
theorem branches (c e : Int) (h : 3*c = e) :
    2*c + 2*(2*c-e) = 0 ∧ 2*(2*c) + (2*c-e) = e := by omega

/-- A single unbalanced contact against a lower reference has both calibrated
weak readings and zero response on each colour. -/
theorem unbalanced (e : Int) :
    let a : List Contact := []
    let b : List Contact := [⟨lower,e⟩]
    response a b upper = 0 ∧ response a b lower = -e ∧
    response a b red = 0 ∧ response a b green = 0 ∧ response a b blue = 0 := by
  simp [response, panel, hit]

end ReciprocalSeam.ExchangeMeter
