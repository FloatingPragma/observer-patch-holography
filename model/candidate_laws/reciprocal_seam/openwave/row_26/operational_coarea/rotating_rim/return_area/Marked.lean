import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-!
Marked work on the four-owner star. The two measured spectator contrasts
are inputs. Count missing offers among the three central contacts on
accepted trials. Equating this count with an independently measured area
or the incident work with stress is a separate physical hypothesis.
-/

namespace ReciprocalSeam.ReturnArea.Marked
noncomputable section
set_option autoImplicit false

/-- Among nonnegative linear readers, invariance under the two measured
neutral substitutions leaves just the ray supported at Y. -/
theorem unique_reader (x y b c : ℝ)
    (hx : 0 ≤ x) (hy : 0 ≤ y) (hb : 0 ≤ b) (hc : 0 ≤ c)
    (hB : (33/4)*x + 0*y + (101/4)*b + 0*c = 0)
    (hC : (33/4)*x + 0*y + 0*b + (101/4)*c = 0) :
    x = 0 ∧ 0 ≤ y ∧ b = 0 ∧ c = 0 := by
  exact ⟨by linarith, hy, by linarith, by linarith⟩

/-- Birth odd, two outlet odds, birth flux square and the two outlet
squares. For a sole central contact the incident flux is minus three. -/
theorem y_work :
    (1 + 1/2 + ((3/2)^2 + 2*(3/4)^2)/18 : ℝ) = 27/16 ∧
    (1 + 1/2 + ((0^2+3^2)/2 + 2*(3/2)^2)/18 : ℝ) = 2 ∧
    (2 * (8 + 1/2) : ℝ) = 17 := by
  norm_num

def binaryWork (p : ℝ) := (1-p)*(27/16) + p*17

theorem binary_slope (p r : ℝ) :
    binaryWork p - binaryWork r = (245/16)*(p-r) := by
  unfold binaryWork
  ring

/-- q is the missing-contact probability. Condition on Y present.
The three terms correspond to two, one and zero other live contacts. -/
def openWork (q : ℝ) := 27/16 + q^2*(2-27/16)

theorem open_panel (q : ℝ) :
    (1-q)^2*(27/16) + 2*q*(1-q)*(27/16) + q^2*2 = openWork q ∧
    2*q*(1-q) + 2*q^2 = 2*q := by
  unfold openWork
  constructor <;> ring

def closedCount (q : ℝ) := 1 + 2*q/(1+q)

/-- When Y is missing, the first live spare must be vacant. Its common
vacancy probability v cancels. A trial with no live spare is rejected. -/
theorem closed_panel (q v : ℝ) (hq : 0 ≤ q) (hu : q < 1) (hv : 0 < v) :
    (v*((1-q)^2 + 4*q*(1-q))) / (v*((1-q)^2 + 2*q*(1-q))) = closedCount q := by
  have h : 0 < 1-q := by linarith
  have d : 0 < 1+q := by linarith
  have den : 0 < v*((1-q)^2 + 2*q*(1-q)) := by
    rw [show (1-q)^2 + 2*q*(1-q) = (1-q)*(1+q) by ring]
    exact mul_pos hv (mul_pos h d)
  unfold closedCount
  have hs : 1 + 2*q/(1+q) = (1+3*q)/(1+q) := by
    rw [eq_div_iff d.ne', add_mul, div_mul_cancel₀ _ d.ne']
    ring
  rw [hs, div_eq_div_iff den.ne' d.ne']
  ring

/-- p is the conditional probability of Y missing among accepted trials. -/
def work (q p : ℝ) := (1-p)*openWork q + p*17

def losses (q p : ℝ) := (1-p)*(2*q) + p*closedCount q

theorem proportional (q p r : ℝ) :
    (losses q p - losses q r)*(17-openWork q) =
      (work q p - work q r)*(closedCount q - 2*q) := by
  unfold work losses
  ring

theorem native (p r : ℝ) :
    let q : ℝ := 31/256
    17 - openWork q = 16051515/1048576 ∧
    closedCount q - 2*q = 35775/36736 ∧
    307118987 * (losses q p - losses q r) = 19537920 * (work q p - work q r) := by
  dsimp [losses, work, closedCount, openWork]
  norm_num
  ring

/- Independent missing offers with probability q. When Y is missing,
the first live spare must be vacant, with rates r and t respectively.
Group the seven accepted masks by the number of missing contacts. -/
def accepted (q r t : ℝ) := (1-q) + q*(1-q)*(r + q*t)
def missingY (q r t : ℝ) := q*(1-q)*(r + q*t) / accepted q r t
def zeroMass (q r t : ℝ) := (1-q)^3 / accepted q r t
def oneMass (q r t : ℝ) := q*(1-q)^2*(2+r) / accepted q r t
def bridge (q r t : ℝ) := q^2*(1-q)*(1+r+t) / accepted q r t

theorem accepted_masses (q r t : ℝ) (h : 0 < accepted q r t) :
    zeroMass q r t + oneMass q r t + bridge q r t = 1 ∧
    zeroMass q r t = (1-q)^2*(1-missingY q r t) := by
  unfold zeroMass oneMass bridge missingY
  constructor
  · rw [← add_div, ← add_div, div_eq_iff h.ne']
    unfold accepted
    ring
  · have hs (x : ℝ) : 1 - x / accepted q r t = (accepted q r t - x) / accepted q r t := by
      rw [sub_div, div_self h.ne']
    rw [hs, ← mul_div_assoc, div_left_inj' h.ne']
    unfold accepted
    ring

/-- The first active contact has squared flux 9/4, or 9/2 on a bridge.
The count is the indicator of at least one closure plus that of two. -/
def firstWork (a b c : ℝ) := (a+b)*(1+(9/4)/18) + c*(1+(9/2)/18)

theorem bridge_identity (a b c : ℝ) (h : a+b+c = 1) :
    b + 2*c = (1-a) + c ∧ firstWork a b c = 9/8 + c/8 := by
  unfold firstWork
  constructor <;> linarith

def meanCount (q r t : ℝ) := oneMass q r t + 2*bridge q r t
def meanFirst (q r t : ℝ) := firstWork (zeroMass q r t) (oneMass q r t) (bridge q r t)

/-- Two energy readings recover the change in mean count even when
the two spare vacancy rates vary independently between panels. -/
theorem two_readings (q r t r' t' : ℝ)
    (h : 0 < accepted q r t) (h' : 0 < accepted q r' t') :
    (17-openWork q) * (meanCount q r t - meanCount q r' t' -
      8*(meanFirst q r t - meanFirst q r' t')) =
    (1-q)^2 * (work q (missingY q r t) - work q (missingY q r' t')) := by
  obtain ⟨hn, ha⟩ := accepted_masses q r t h
  obtain ⟨hn', ha'⟩ := accepted_masses q r' t' h'
  obtain ⟨hc, hu⟩ := bridge_identity _ _ _ hn
  obtain ⟨hc', hu'⟩ := bridge_identity _ _ _ hn'
  unfold meanCount meanFirst work
  rw [hc, hc', hu, hu', ha, ha']
  ring

assert_no_sorry unique_reader
assert_no_sorry y_work
assert_no_sorry binary_slope
assert_no_sorry open_panel
assert_no_sorry closed_panel
assert_no_sorry proportional
assert_no_sorry native
assert_no_sorry accepted_masses
assert_no_sorry bridge_identity
assert_no_sorry two_readings
end
end ReciprocalSeam.ReturnArea.Marked
