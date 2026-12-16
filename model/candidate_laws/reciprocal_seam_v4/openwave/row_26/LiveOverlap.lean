import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NoncommRing
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-! Two active signs with one intervening write. The first projector commutes
with that write. At the second appointment x and y are adjacent odd projectors
on binary letters. The full matched family and the pressure conditions are
checked separately in live_overlap.py. -/

namespace ReciprocalSeam.LiveOverlap

section Operator
variable {R : Type*} [Ring R]

/-- Three times the mixed sector projector. The second term is the effect
for first even, then odd, including the first interrogation. -/
def W (x y : R) := 3*x + 4*(1-x)*y*(1-x)

theorem symm {x y : R} (xy : 4*x*y*x = x) :
    W x y = 4*(x+y-x*y-y*x) := by
  calc
    _ = 4*(x+y-x*y-y*x) + 4*x*y*x - x := by unfold W; noncomm_ring
    _ = _ := by rw [xy, add_sub_cancel_right]

theorem right {x : R} (y : R) (hx : x*x=x) : W x y * x = 3*x := by
  have h : (1-x)*x = 0 := by rw [sub_mul, one_mul, hx, sub_self]
  unfold W
  rw [add_mul, mul_assoc _ x x, hx, mul_assoc, h, mul_zero, add_zero]

theorem central {x y : R} (hx : x*x=x) (hy : y*y=y)
    (xy : 4*x*y*x = x) (yx : 4*y*x*y = y) :
    W x y = W y x ∧ W x y * W x y = 3*W x y := by
  have he : W x y = W y x := by rw [symm xy, symm yx]; noncomm_ring
  have h₁ := right y hx
  have h₂ : W x y * y = 3*y := by rw [he]; exact right x hy
  refine ⟨he, ?_⟩
  calc
    _ = W x y * (4*(x+y-x*y-y*x)) := by rw [← symm xy]
    _ = 4*(W x y*x+W x y*y-W x y*x*y-W x y*y*x) := by noncomm_ring
    _ = _ := by rw [h₁,h₂,symm xy]; noncomm_ring
end Operator

open Real
noncomputable section

def bulk (p w : ℝ) :=
  -((1-w)*log (1-w) + p*log p + (w-p)*log (w-p))

def edge (w : ℝ) := (1-w)*log 8 + w*log 6

/-- Reference probabilities 8/20, 6/20 and 6/20. A measured rank change
controls both slopes. This does not identify a proper physical area. -/
theorem balance {p w : ℝ → ℝ} {r a b : ℝ}
    (hp : HasDerivAt p a r) (hw : HasDerivAt w b r)
    (p₀ : p r=3/10) (w₀ : w r=3/5) :
    HasDerivAt (fun t => bulk (p t) (w t)) (log (4/3)*b) r ∧
    HasDerivAt (fun t => edge (w t)) (-(log (4/3)*b)) r := by
  have h := hw.const_sub 1
  have g := hw.sub hp
  constructor
  · have l : log (4/3) = log (1-3/5)-log (3/10) := by
      rw [← log_div (by norm_num) (by norm_num)]; norm_num
    unfold bulk
    convert (((h.mul (h.log (by dsimp; rw [w₀]; norm_num))).add
      (hp.mul (hp.log (by rw [p₀]; norm_num)))).add
      (g.mul (g.log (by dsimp; rw [p₀,w₀]; norm_num)))).neg using 1
    dsimp
    rw [l, p₀,w₀,show (3:ℝ)/5-3/10=3/10 by norm_num]
    ring
  · have l : log (4/3) = log 8-log 6 := by
      rw [← log_div (by norm_num) (by norm_num)]; norm_num
    unfold edge
    convert (h.mul_const (log 8)).add (hw.mul_const (log 6)) using 1
    rw [l]
    ring

theorem agreement {b c x y : ℝ} (outer : 3*b+4*x = -20*c+15*b)
    (inner : 3*b+4*y = 14*c-6*b) :
    (52*b-4*x)/10 = 2*c+4*b ∧ (37*b+4*y)/7 = 2*c+4*b ∧
    (34*(b+4*x/3)+55*(b+4*y/3))/15 = 2*c+4*b := by
  constructor
  · linarith
  constructor <;> linarith

assert_no_sorry central
assert_no_sorry balance
assert_no_sorry agreement

end
end ReciprocalSeam.LiveOverlap
