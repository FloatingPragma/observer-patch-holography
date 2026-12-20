import Mathlib.Algebra.BigOperators.Group.List.Basic
import Mathlib.Data.Int.Basic
import Mathlib.Data.Fintype.Basic
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-!
# Exact balance of load deviations in Latch

Orient a contact towards the home whose gain we count. All four loads
are in {0,1,2}. The two possible odd splits are both legal. No timing,
physical energy, entropy reference or geometric weight is inferred here.
-/

namespace UnisonLatch.Balance

abbrev Load := Fin 3

def e (a : Load) : ℤ := ((a.val : ℤ) - 1)^2

structure Contact where
  a : Load
  b : Load
  x : Load
  y : Load

def Contact.legal (c : Contact) : Prop :=
  c.a.val + c.b.val = c.x.val + c.y.val ∧
  c.x.val ≤ c.y.val + 1 ∧ c.y.val ≤ c.x.val + 1

def Contact.f (c : Contact) : ℤ := (c.x.val : ℤ) - c.a.val

def Contact.t (c : Contact) : ℤ :=
  if (c.a = 0 ∧ c.b = 2) ∨ (c.a = 2 ∧ c.b = 0) then 1 else 0

def Contact.J (c : Contact) : ℤ := ((c.a.val : ℤ) + c.b.val - 2) * c.f

def Contact.reverse (c : Contact) : Contact := ⟨c.b, c.a, c.y, c.x⟩

theorem reversal (c : Contact) (ok : c.legal) :
    c.reverse.legal ∧ c.reverse.f = -c.f ∧ c.reverse.t = c.t ∧
      c.reverse.J = -c.J := by
  unfold Contact.legal at ok
  have hf : c.reverse.f = -c.f := by
    simp only [Contact.f, Contact.reverse]
    omega
  refine ⟨?_, hf, ?_, ?_⟩
  · simp only [Contact.reverse, Contact.legal]
    omega
  · simp only [Contact.t, Contact.reverse]
    congr 1
    apply propext
    tauto
  · rw [Contact.J, hf, Contact.J]
    simp only [Contact.reverse]
    ring

/-- Each strict comparison removes one deviation at each endpoint.
Every other change of deviation is a transport. -/
theorem balance (c : Contact) (ok : c.legal) :
    e c.x - e c.a + c.t = c.J ∧ e c.y - e c.b + c.t = -c.J := by
  revert ok
  rcases c with ⟨a, b, x, y⟩
  unfold Contact.legal
  revert a b x y
  decide

theorem odd (c : Contact) (h : (c.a.val + c.b.val) % 2 = 1) :
    |c.J| = |c.f| := by
  have z : (c.a.val : ℤ) + c.b.val - 2 = -1 ∨ (c.a.val : ℤ) + c.b.val - 2 = 1 := by
    omega
  rcases z with z | z <;> simp [Contact.J, z]

theorem odd_transfer (c : Contact) (ok : c.legal)
    (h : (c.a.val + c.b.val) % 2 = 1) (moves : c.f ≠ 0) : |c.J| = 1 := by
  revert ok h moves
  rcases c with ⟨a, b, x, y⟩
  unfold Contact.legal
  revert a b x y
  decide

theorem strict (c : Contact) (ok : c.legal) (h : c.t = 1) :
    c.J = 0 ∧ |c.f| = 1 := by
  revert ok h
  rcases c with ⟨a, b, x, y⟩
  unfold Contact.legal
  revert a b x y
  decide

/-- Signed gains for the two orientations of an unordered offer pair. -/
def gain (a b : Load) (wins : Bool) : ℤ :=
  (((a.val + b.val + wins.toNat) / 2 : ℕ) : ℤ) - a.val

theorem legal_iff (c : Contact) :
    c.legal ↔ c.a.val + c.b.val = c.x.val + c.y.val ∧
      (c.f = gain c.a c.b false ∨ c.f = gain c.a c.b true) := by
  rcases c with ⟨a, b, x, y⟩
  unfold Contact.legal
  revert a b x y
  decide

def quietExtreme (a b : Load) : ℤ := if a = b ∧ a ≠ 1 then 1 else 0

/-- With an independent fair orientation the first two terms are twice
the mean squared gain. Equal extreme loads contribute two without moving. -/
theorem fair (a b : Load) :
    e a + e b = (gain a b false)^2 + (gain a b true)^2 + 2 * quietExtreme a b := by
  revert a b
  decide

/-- Current cancels on an internal edge with equal weights. The strict
loss remains at both endpoints, including on such an edge. -/
theorem weighted (c : Contact) (ok : c.legal) (u v : ℝ) :
    u * ((e c.x : ℝ) - e c.a) + v * ((e c.y : ℝ) - e c.b) =
      (u - v) * c.J - (u + v) * c.t := by
  obtain ⟨left, right⟩ := balance c ok
  have hx := congrArg (fun z : ℤ => (z : ℝ)) left
  have hy := congrArg (fun z : ℤ => (z : ℝ)) right
  simp only [Int.cast_add, Int.cast_sub, Int.cast_neg] at hx hy
  rw [eq_sub_of_add_eq hx, eq_sub_of_add_eq hy]
  ring

/-- A contact list from the viewpoint of one home. -/
def ordered : Load → List Contact → Load → Prop
  | start, [], finish => start = finish
  | start, c :: cs, finish => c.legal ∧ c.a = start ∧ ordered c.x cs finish

theorem telescope {start finish : Load} {cs : List Contact}
    (valid : ordered start cs finish) :
    e finish - e start + (cs.map Contact.t).sum = (cs.map Contact.J).sum := by
  induction cs generalizing start with
  | nil =>
    change start = finish at valid
    simp [valid]
  | cons c cs ih =>
    obtain ⟨ok, ha, tail⟩ := valid
    have step := (balance c ok).1
    have rest := ih tail
    simp only [List.map_cons, List.sum_cons]
    rw [ha] at step
    omega

/-- The odd and even coefficients of any score depending on one load. -/
noncomputable def skew (g : Load → ℝ) := (g 2 - g 0) / 2
noncomputable def weight (g : Load → ℝ) := (g 2 + g 0) / 2 - g 1

theorem score_form (g : Load → ℝ) (a : Load) :
    g a = g 1 + skew g * ((a.val : ℝ) - 1) + weight g * (e a : ℝ) := by
  have cases : ∀ k : Load, k = 0 ∨ k = 1 ∨ k = 2 := by decide
  rcases cases a with rfl | rfl | rfl <;> norm_num [e, skew, weight] <;> ring

theorem score_current (g : Load → ℝ) (c : Contact) (ok : c.legal) :
    g c.x - g c.a + weight g * c.t = skew g * c.f + weight g * c.J := by
  have hx := congrArg (fun z : ℤ => (z : ℝ)) (balance c ok).1
  simp only [Int.cast_add, Int.cast_sub] at hx
  rw [score_form g c.x, score_form g c.a, ← hx, Contact.f, Int.cast_sub]
  simp only [Int.cast_natCast]
  ring

/-- A single constant payment per strict witness and opposite currents
at the two homes leave no additional freedom once g is fixed. -/
theorem unique (g : Load → ℝ) (d : ℝ) (j : Contact → ℝ)
    (rule : ∀ c : Contact, c.legal →
      g c.x - g c.a + d * c.t = j c ∧ g c.y - g c.b + d * c.t = -j c) :
    d = weight g ∧ ∀ c : Contact, c.legal → j c = skew g * c.f + weight g * c.J := by
  have hx := rule ⟨0, 2, 1, 1⟩ (by unfold Contact.legal; decide)
  norm_num [Contact.t] at hx
  have hd : d = weight g := by
    unfold weight
    obtain ⟨hl, hr⟩ := hx
    linear_combination (hl + hr) / 2
  refine ⟨hd, fun c ok => ?_⟩
  rw [← (rule c ok).1, hd, score_current g c ok]

/-- With a unit payment, vacancy–double symmetry and zero on singles
select the deviation and its current within this class of scores. -/
theorem symmetric (g : Load → ℝ) (j : Contact → ℝ)
    (symm : g 0 = g 2) (base : g 1 = 0)
    (rule : ∀ c : Contact, c.legal →
      g c.x - g c.a + (c.t : ℝ) = j c ∧ g c.y - g c.b + (c.t : ℝ) = -j c) :
    (∀ a : Load, g a = (e a : ℝ)) ∧ ∀ c : Contact, c.legal → j c = (c.J : ℝ) := by
  obtain ⟨hw, hj⟩ := unique g 1 j (by simpa only [one_mul] using rule)
  have hs : skew g = 0 := by simp [skew, symm]
  constructor
  · intro a
    simpa only [base, hs, ← hw, zero_mul, zero_add, one_mul] using score_form g a
  · intro c ok
    simpa only [hs, ← hw, zero_mul, zero_add, one_mul] using hj c ok

assert_no_sorry reversal
assert_no_sorry balance
assert_no_sorry odd
assert_no_sorry odd_transfer
assert_no_sorry strict
assert_no_sorry legal_iff
assert_no_sorry fair
assert_no_sorry weighted
assert_no_sorry telescope
assert_no_sorry score_form
assert_no_sorry score_current
assert_no_sorry unique
assert_no_sorry symmetric

end UnisonLatch.Balance
