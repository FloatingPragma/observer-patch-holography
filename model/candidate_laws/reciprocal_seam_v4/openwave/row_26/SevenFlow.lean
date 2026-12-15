import Mathlib.Data.Real.Basic
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! One marked colour at the fifth stop. All velocities use the signed
A…G coordinates of the supplied chart per continuing write. Amplitudes
are real and imaginary pairs. For mixtures the expanded readings and
currents are affine. test_seven_flow.py checks the detector effects and
the two visits as matrices on all seven columns. -/

namespace ReciprocalSeam.SevenFlow

noncomputable section

abbrev Amp := ℝ × ℝ

def pop (x : Amp) := x.1^2+x.2^2
def re (x y : Amp) := x.1*y.1+x.2*y.2
def im (x y : Amp) := x.1*y.2-x.2*y.1

/-- Output at the first site of (I+i Swap)/(1+i). -/
def turn (x y : Amp) : Amp :=
  ((x.1+x.2+y.1-y.2)/2, (x.2-x.1+y.1+y.2)/2)

def current (x y : Amp) := (pop x - pop y)/2 + im x y

theorem exchange (x y : Amp) :
    pop (turn x y) = pop x - current x y ∧
    pop (turn y x) = pop y + current x y := by
  unfold current turn pop im
  constructor <;> ring

/-- h = 1/√2. The coefficients of the transverse phase are cosine and sine.
The subtracted pair reading is μij − 1/2 + ni + nj. -/
def phase (p q x y : Amp) :=
  (p.1*q.1+p.2*q.2)*re x y - (p.2*q.1-p.1*q.2)*im x y

theorem decode {h : ℝ} (norm : 2*h^2 = 1) (x y p q : Amp)
    {μ ν : ℝ} (single : μ = h*(1-2*pop x))
    (pair : ν = h^2*(1-2*pop x-2*pop y+2*phase p q x y)) :
    (1-2*h*μ)/2 = pop x ∧
    ν-1/2+pop x+pop y = phase p q x y := by
  rw [single, pair]
  constructor
  · linear_combination (pop x - 1/2)*norm
  · linear_combination ((1-2*pop x-2*pop y+2*phase p q x y)/2)*norm

/-- Same pair term when the longitudinal coefficient is 1/2. -/
theorem tilted (x y p q : Amp) {μ ν τ : ℝ}
    (first : μ = (1-2*pop x)/2)
    (second : ν = (1-2*pop y)/2)
    (joint : τ = (1-2*pop x-2*pop y+6*phase p q x y)/4) :
    1/2-μ = pop x ∧
    (2/3)*(τ+1/4-(μ+ν)/2) = phase p q x y := by
  rw [first, second, joint]
  constructor <;> ring

/-- CD and BF at visit six, AB and DE at visit seven. C and A
both have phase zero. The signs use conjugate(x) times y. -/
theorem directed {h : ℝ} (norm : 2*h^2 = 1) (a b c d e f : Amp) :
    current c d = (pop c-pop d)/2 + phase (1,0) (0,1) c d ∧
    current b f = (pop b-pop f)/2 - phase (-h,h) (h,h) b f ∧
    current a (turn b f) = (pop a-pop b+current b f)/2 +
      h*(phase (1,0) (-h,h) a b + phase (1,0) (h,h) a f) ∧
    current (turn d c) e = (pop d-pop e+current c d)/2 +
      h*(phase (0,1) (-h,h) d e + phase (1,0) (-h,h) c e) := by
  refine ⟨?_, ?_, ?_, ?_⟩
  · unfold current phase; ring
  · unfold current phase
    linear_combination -(im b f) * norm
  · conv_lhs => unfold current
    rw [(exchange b f).1]
    unfold phase turn re im
    linear_combination (-( -(a.1*b.1+a.2*b.2) + (a.1*b.2-a.2*b.1) +
      (a.1*f.1+a.2*f.2) + (a.1*f.2-a.2*f.1))/2)*norm
  · conv_lhs => unfold current
    rw [(exchange c d).2]
    unfold phase turn re im
    linear_combination (-( (d.1*e.1+d.2*e.2) + (d.1*e.2-d.2*e.1) -
      (c.1*e.1+c.2*e.2) + (c.1*e.2-c.2*e.1))/2)*norm

/-- In order, a…g are the seven measured populations. -/
def chart (a b _c d e f g : ℝ) : ℝ × ℝ × ℝ :=
  (b+d+3*f+3*g, -2*a-b+d+2*e-f+g, b+d)

theorem motion (a b c d e f g ab bf cd de : ℝ) :
    let x := chart a b c d e f g
    let y := chart (a-ab) (b-bf+ab) (c-cd) (d+cd-de) (e+de) (f+bf) g
    ((y.1-x.1)/2,(y.2.1-x.2.1)/2,(y.2.2-x.2.2)/2) =
      ((ab+cd+2*bf-de)/2,(ab+cd+de)/2,(ab+cd-bf-de)/2) := by
  dsimp [chart]
  congr 1 <;> first | ring1 | (congr 1 <;> ring1)

assert_no_sorry exchange
assert_no_sorry decode
assert_no_sorry tilted
assert_no_sorry directed
assert_no_sorry motion

end

end ReciprocalSeam.SevenFlow
