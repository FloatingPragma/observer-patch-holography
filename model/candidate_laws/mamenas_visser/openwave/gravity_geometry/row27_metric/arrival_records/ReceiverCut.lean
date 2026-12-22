import Mathlib.Data.Real.Basic
import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

namespace MVReceiverCut

/-- A finite shared booking tape. At a protected-sector cut the shared innovation
has the same value for either private preparation. The two native rotations
then act locally. Local state types may include the entire observer log. -/
inductive Booking (Near Far : Type*) where
  | near (step : Near → Near)
  | far (step : Far → Far)
  | bridge (mark : Bool) (nearTurn : Bool → Near → Near) (farTurn : Bool → Far → Far)

def applyBooking {N F : Type*} (x : N × F) : Booking N F → N × F
  | .near step => (step x.1, x.2)
  | .far step => (x.1, step x.2)
  | .bridge mark a b => (a mark x.1, b mark x.2)

def remoteOnly {N F : Type*} (f : F) : Booking N F → F
  | .near _ => f
  | .far step => step f
  | .bridge mark _ b => b mark f

/-- A crossing mark and both of its rotations are allowed at this cut. -/
theorem one_step {N F : Type*} (x : N × F) (b : Booking N F) :
    (applyBooking x b).2 = remoteOnly x.2 b := by
  cases b <;> rfl

theorem transcript_projection {N F : Type*} (tape : List (Booking N F)) (x : N × F) :
    (tape.foldl applyBooking x).2 = tape.foldl remoteOnly x.2 := by
  induction tape generalizing x with
  | nil => rfl
  | cons b tail ih =>
    simp only [List.foldl_cons]
    rw [ih, one_step]

/-- Every local receiver statistic, including its first stopping time, has the
same value on the coupled tape under any emitter intervention at the near side. -/
theorem whole_receiver {N F Out : Type*} (tape : List (Booking N F))
    (a b : N) (f : F) (read : F → Out) :
    read (tape.foldl applyBooking (a, f)).2 =
      read (tape.foldl applyBooking (b, f)).2 := by
  simp only [transcript_projection]

/-- Any randomized opening or decoder can be included in the common tape.
Integrating over the private innovations preserves equality of every event. -/
theorem receiver_probabilities {S N F : Type*} [Fintype S] (weight : S → ℝ)
    (tape : S → List (Booking N F)) (a b : S → N) (f : S → F) (event : F → ℝ) :
    (∑ s, weight s * event ((tape s).foldl applyBooking (a s, f s)).2) =
    (∑ s, weight s * event ((tape s).foldl applyBooking (b s, f s)).2) := by
  apply Finset.sum_congr rfl
  intro s _
  rw [whole_receiver (tape s) (a s) (b s) (f s) event]

/-- If the receiver returns the same answer to both equally likely settings,
it is right on exactly one. -/
theorem one_correct (report : Bool) :
    (if report = false then 1 else 0) + (if report = true then 1 else 0) = (1 : ℕ) := by
  cases report <;> decide

/-- On the all-positive branch of a native SWAP visit neither input changes.
The next such visit has the same survival probability even on the same stock. -/
def survive (p : ℝ) : ℕ → ℝ
  | 0 => 1
  | n+1 => survive p n * p

theorem fixed_positive_branch (p : ℝ) (n : ℕ) : survive p n = p ^ n := by
  induction n with
  | zero => simp [survive]
  | succ n ih => rw [survive, ih, pow_succ]

theorem two_positive_ports (a b : ℝ) (n : ℕ) :
    survive a n * survive b n = a ^ n * b ^ n := by simp [fixed_positive_branch]

/-- If both mixtures contain the same subdistribution, their probabilities
for any detector event differ by at most the largest residual mass. -/
theorem shared_heralded_law {x y common left right eps : ℝ}
    (hx : x = common + left) (hy : y = common + right)
    (hl : 0 ≤ left) (hr : 0 ≤ right) (hl' : left ≤ eps) (hr' : right ≤ eps) :
    -eps ≤ x-y ∧ x-y ≤ eps := by constructor <;> linarith

/-- A causal clock may conservatively let every scheduled contact carry influence. -/
def expand {I : Type*} (reached : I → Prop) (a b x : I) : Prop :=
  reached x ∨ ((x = a ∨ x = b) ∧ (reached a ∨ reached b))

def bookingUpdate {I V : Type*} [DecidableEq I] (a b : I)
    (f : V → V → V × V) (w : I → V) (x : I) : V :=
  if x = a then (f (w a) (w b)).1 else if x = b then (f (w a) (w b)).2 else w x

theorem outside_mark {I V Y : Type*} {reached : I → Prop} {u v : I → V}
    (same : ∀ x, ¬reached x → u x = v x) (a b : I)
    (ha : ¬reached a) (hb : ¬reached b) (read : V → V → Y) :
    read (u a) (u b) = read (v a) (v b) := by rw [same a ha, same b hb]

/-- Outside the updated cone, the two prepared worlds still agree. Together
with outside_mark this gives a bound for an arbitrary finite appointment list. -/
theorem outside_after {I V : Type*} [DecidableEq I] {reached : I → Prop}
    {u v : I → V} (same : ∀ x, ¬reached x → u x = v x)
    (a b : I) (f : V → V → V × V) (x : I) (h : ¬expand reached a b x) :
    bookingUpdate a b f u x = bookingUpdate a b f v x := by
  by_cases inc : x = a ∨ x = b
  · have ha : ¬reached a := fun y => h (Or.inr ⟨inc, Or.inl y⟩)
    have hb : ¬reached b := fun y => h (Or.inr ⟨inc, Or.inr y⟩)
    have hx : u x = v x := same x (fun y => h (Or.inl y))
    simp only [bookingUpdate, same a ha, same b hb, hx]
  · have ha : x ≠ a := fun y => inc (Or.inl y)
    have hb : x ≠ b := fun y => inc (Or.inr y)
    simp only [bookingUpdate, if_neg ha, if_neg hb]
    exact same x (fun y => h (Or.inl y))

assert_no_sorry outside_after
assert_no_sorry shared_heralded_law
assert_no_sorry whole_receiver
assert_no_sorry receiver_probabilities
end MVReceiverCut
