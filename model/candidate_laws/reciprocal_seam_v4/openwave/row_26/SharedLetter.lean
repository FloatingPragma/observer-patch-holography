import Mathlib.Data.Complex.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! One marker at site 3 of the six-holder guide. The common electric
phase is removed. Each row is a terminal reading on a fresh preparation. -/

namespace ReciprocalSeam.SharedLetter

abbrev Amp := ℚ × ℚ

def turn (x y : Amp) : Amp :=
  ((x.1+x.2+y.1-y.2)/2, (x.2-x.1+y.1+y.2)/2)

def hit (x : Amp) : ℚ := x.1^2+x.2^2

noncomputable def lift (x : Amp) : ℂ := x.1 + Complex.I*x.2

/-- The first output of (I+iS)/(1+i). Exchange the arguments for the second. -/
theorem gate (x y : Amp) :
    lift (turn x y) = (lift x + Complex.I*lift y)/(1+Complex.I) := by
  have h : (1:ℂ)+Complex.I ≠ 0 := by
    intro e
    have := congrArg Complex.re e
    norm_num at this
  apply (eq_div_iff h).mpr
  unfold lift turn
  push_cast
  ring_nf
  simp only [Complex.I_sq]
  ring

theorem probability (x : Amp) :
    (hit x : ℝ) = Complex.normSq (lift x) := by
  simp [hit, lift, Complex.normSq_apply]
  ring

structure Guide where
  a : Amp
  b : Amp
  c : Amp
  d : Amp
  e : Amp
  f : Amp

def first (v : Guide) : Guide :=
  ⟨v.a, turn v.b v.c, turn v.c v.b, turn v.d v.e, turn v.e v.d, v.f⟩

def second (v : Guide) : Guide :=
  ⟨turn v.a v.b, turn v.b v.a, turn v.c v.d, turn v.d v.c, turn v.e v.f, turn v.f v.e⟩

def answers (v : Guide) : List ℚ := [hit v.a, hit v.b, hit v.c, hit v.d, hit v.e, hit v.f]

def start : Guide := ⟨0,0,0,(1,0),0,0⟩
def one := first start
def two := second one
def three := first two
def four := second three

theorem survival :
    hit start.d = 1 ∧ hit one.d = 1/2 ∧ hit two.d = 1/4 := by
  norm_num [start, one, two, first, second, turn, hit]

theorem third :
    answers three = [0,1/8,1/8,0,1/2,1/4] := by
  norm_num [answers, three, two, one, start, first, second, turn, hit]

/-- At the next B visit every holder has a positive marker probability. -/
theorem fourth :
    answers four = [1/16,1/16,1/16,1/16,1/8,5/8] := by
  norm_num [answers, four, three, two, one, start, first, second, turn, hit]

assert_no_sorry gate
assert_no_sorry probability
assert_no_sorry survival
assert_no_sorry third
assert_no_sorry fourth

end ReciprocalSeam.SharedLetter
