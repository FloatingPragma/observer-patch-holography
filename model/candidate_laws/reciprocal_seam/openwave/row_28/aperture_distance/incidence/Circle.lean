import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-!
Null incidence in a common flat conformal chart, after putting the two
timelike tips at (−1,0) and (1,0). All statements concern null separation.
Visibility, time orientation and the assignment of events are separate.
-/

namespace ApertureCircle

abbrev V := ℝ × ℝ × ℝ

def origin : V := (0, 0, 0)

def delta (x y : V) : V :=
  (x.1 - y.1, x.2.1 - y.2.1, x.2.2 - y.2.2)

def dot (x y : V) : ℝ :=
  x.1*y.1 + x.2.1*y.2.1 + x.2.2*y.2.2

def cross (x y : V) : V :=
  (x.2.1*y.2.2 - x.2.2*y.2.1, x.2.2*y.1 - x.1*y.2.2,
   x.1*y.2.1 - x.2.1*y.1)

private theorem zero_dot (x : V) : dot origin x = 0 := by
  simp [dot, origin]

private theorem comm (x y : V) : dot x y = dot y x := by
  unfold dot
  ring

private theorem definite {x : V} (h : dot x x = 0) : x = origin := by
  unfold dot at h
  have a : x.1 = 0 := by nlinarith [sq_nonneg x.2.1, sq_nonneg x.2.2]
  have b : x.2.1 = 0 := by nlinarith [sq_nonneg x.1, sq_nonneg x.2.2]
  have c : x.2.2 = 0 := by nlinarith [sq_nonneg x.1, sq_nonneg x.2.1]
  exact Prod.ext a (Prod.ext b c)

private theorem apart {x y : V} (h : x ≠ y) : dot (delta x y) (delta x y) ≠ 0 := by
  intro z
  have d := definite z
  apply h
  exact Prod.ext (sub_eq_zero.mp (congrArg Prod.fst d))
    (Prod.ext (sub_eq_zero.mp (congrArg (fun v : V => v.2.1) d))
              (sub_eq_zero.mp (congrArg (fun v : V => v.2.2) d)))

private theorem lagrange (x y s t : V) :
    dot (cross x y) (cross s t) = dot x s * dot y t - dot x t * dot y s := by
  unfold dot cross
  ring

private theorem triple (x y s t : V) :
    dot (cross s (cross x y)) t = dot s y * dot x t - dot s x * dot y t := by
  unfold dot cross
  ring

private theorem normal {x y s : V} (a : dot s x = 0) (b : dot s y = 0) :
    cross s (cross x y) = origin := by
  apply definite
  rw [triple, a, b]
  ring

private theorem parallel {s g t : V} (nz : s ≠ origin) (p : cross s g = origin)
    (orth : dot s t = 0) : dot g t = 0 := by
  have e := lagrange s g s t
  rw [p, zero_dot, orth, zero_mul, sub_zero] at e
  exact (mul_eq_zero.mp e.symm).resolve_left (fun z => nz (definite z))

private theorem chord {x y : V} (x1 : dot x x = 1) (y1 : dot y y = 1) :
    2 * dot (delta x y) y = -dot (delta x y) (delta x y) := by
  unfold dot delta at *
  linear_combination x1 - y1

/-- No line contains three distinct points of the unit sphere. -/
theorem noncollinear {x y z : V}
    (hx : dot x x = 1) (hy : dot y y = 1) (hz : dot z z = 1)
    (xy : x ≠ y) (xz : x ≠ z) (yz : y ≠ z) :
    cross (delta y x) (delta z x) ≠ origin := by
  intro bad
  let a := delta y x
  let b := delta z x
  have ha : 2 * dot a x = -dot a a := chord hy hx
  have hb : 2 * dot b x = -dot b b := chord hz hx
  have na : dot a a ≠ 0 := apart (Ne.symm xy)
  have nb : dot b b ≠ 0 := apart (Ne.symm xz)
  have ea := lagrange a b x a
  have eb := lagrange a b x b
  change cross a b = origin at bad
  rw [bad, zero_dot, comm b a] at ea
  rw [bad, zero_dot] at eb
  have p : dot a a * (dot a b - dot b b) = 0 := by
    linear_combination 2 * ea + dot a b * ha - dot a a * hb
  have q : dot b b * (dot a a - dot a b) = 0 := by
    linear_combination 2 * eb + dot b b * ha - dot a b * hb
  have h := (mul_eq_zero.mp p).resolve_left na
  have k := (mul_eq_zero.mp q).resolve_left nb
  apply apart yz
  dsimp [a,b,dot,delta] at h k ⊢
  linear_combination k - h

/-- Three noncollinear points fix the plane with nonzero normal r.
    A second normal s may be zero. -/
theorem plane {a b d r s : V} (indep : cross a b ≠ origin) (nr : r ≠ origin)
    (ra : dot r a = 0) (rb : dot r b = 0) (rd : dot r d = 0)
    (sa : dot s a = 0) (sb : dot s b = 0) : dot s d = 0 := by
  have hd := parallel nr (normal ra rb) rd
  have swap : cross (cross a b) s = origin := by
    have h := normal sa sb
    have anti (x y : V) : cross x y = delta origin (cross y x) := by
      unfold cross delta origin
      apply Prod.ext
      · dsimp; ring
      · apply Prod.ext <;> dsimp <;> ring
    rw [anti, h]
    simp [delta, origin]
  exact parallel indep swap hd

structure Event where
  time : ℝ
  pos : V

def tip (t : ℝ) : Event := ⟨t, origin⟩

def null (x y : Event) : Prop :=
  dot (delta x.pos y.pos) (delta x.pos y.pos) = (x.time - y.time)^2

def relay (x : Event) : Prop := null (tip (-1)) x ∧ null (tip 1) x

theorem waist {x : Event} (h : relay x) : x.time = 0 ∧ dot x.pos x.pos = 1 := by
  rcases h with ⟨a,b⟩
  dsimp [null, tip, origin, delta, dot] at a b
  have t : x.time = 0 := by linarith
  rw [t] at b
  exact ⟨t, by unfold dot; linarith⟩

theorem circle {x y : Event} (hy : relay y) :
    null x y ↔ 2 * dot x.pos y.pos = 1 + dot x.pos x.pos - x.time^2 := by
  obtain ⟨t,u⟩ := waist hy
  unfold null
  rw [t]
  unfold dot delta at *
  constructor
  · intro h
    linarith
  · intro h
    linarith

private theorem distinct {x y : Event} (hx : relay x) (hy : relay y) (ne : x ≠ y) :
    x.pos ≠ y.pos := by
  intro e
  have f := (waist hx).1.trans (waist hy).1.symm
  apply ne
  cases x
  cases y
  congr

private theorem cut {x b c : Event} (hb : relay b) (hc : relay c) (xb : null x b) :
    null x c ↔ dot x.pos (delta c.pos b.pos) = 0 := by
  rw [circle hc]
  have z := (circle hb).mp xb
  unfold dot delta at *
  constructor <;> intro h <;> linarith

/-- With two normalized tips, a third distinct tip R and four common
    relays, any S null from the last three is null from the first. -/
theorem incidence {b₁ b₂ b₃ b₄ r s : Event}
    (h₁ : relay b₁) (h₂ : relay b₂) (h₃ : relay b₃) (h₄ : relay b₄)
    (n₂₃ : b₂ ≠ b₃) (n₂₄ : b₂ ≠ b₄) (n₃₄ : b₃ ≠ b₄)
    (rp : r ≠ tip (-1)) (rq : r ≠ tip 1)
    (r₁ : null r b₁) (r₂ : null r b₂) (r₃ : null r b₃) (r₄ : null r b₄)
    (s₂ : null s b₂) (s₃ : null s b₃) (s₄ : null s b₄) :
    null s b₁ := by
  have nr : r.pos ≠ origin := by
    intro e
    have eq := (circle h₂).mp r₂
    rw [e, zero_dot, zero_dot] at eq
    have alt : (r.time+1)*(r.time-1) = 0 := by linarith
    rcases mul_eq_zero.mp alt with lo|hi
    · exact rp (show r = tip (-1) from by
        have h : r.time = -1 := by linarith
        cases r
        simp_all [tip])
    · exact rq (show r = tip 1 from by
        have h : r.time = 1 := by linarith
        cases r
        simp_all [tip])
  have ind := noncollinear (waist h₂).2 (waist h₃).2 (waist h₄).2
    (distinct h₂ h₃ n₂₃) (distinct h₂ h₄ n₂₄) (distinct h₃ h₄ n₃₄)
  exact (cut h₂ h₁ s₂).mpr (plane ind nr
    ((cut h₂ h₃ r₂).mp r₃) ((cut h₂ h₄ r₂).mp r₄) ((cut h₂ h₁ r₂).mp r₁)
    ((cut h₂ h₃ s₂).mp s₃) ((cut h₂ h₄ s₂).mp s₄))

assert_no_sorry noncollinear
assert_no_sorry plane
assert_no_sorry waist
assert_no_sorry circle
assert_no_sorry incidence
end ApertureCircle
