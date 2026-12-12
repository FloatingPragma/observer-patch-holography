import Mathlib.Tactic

namespace ReciprocalSeam.WeakReactions

/-- Each pending primary service has two endpoints and a choice of which
endpoint receives the lower component in a sharp read of a strict write. -/
structure Contact where
  left : ℕ
  right : ℕ
  lowerLeft : Bool

inductive Stock where
  | vacancy | red | green | blue | upper | lower | double
  deriving DecidableEq

open Stock

def load : Stock → ℕ
  | vacancy => 0
  | double => 2
  | _ => 1

abbrev Reading := ℕ → Stock

def fires (w : Reading) (s : Contact) : Bool :=
  (load (w s.left) == 2 && load (w s.right) == 0) ||
  (load (w s.left) == 0 && load (w s.right) == 2)

def serve (w : Reading) (s : Contact) : Reading := fun k =>
  if fires w s then
    if k = s.left then (if s.lowerLeft then lower else upper)
    else if k = s.right then (if s.lowerLeft then upper else lower)
    else w k
  else w k

def flags (w : Reading) : List Contact → List Bool
  | [] => []
  | s :: rest => fires w s :: flags (serve w s) rest

/-- On a fixed schedule the complete list of accepted strict contacts is
independent of all load-one labels and of the two sharp orientations.
Neither the order of service nor the initial loads may change in this comparison. -/
theorem programme_blind (xs ys : List Contact) (w v : Reading)
    (same : ∀ i, load (w i) = load (v i))
    (paths : xs.map (fun s => (s.left, s.right)) = ys.map (fun s => (s.left, s.right))) :
    flags w xs = flags v ys := by
  induction xs generalizing ys w v with
  | nil =>
    simp at paths
    simp [paths, flags]
  | cons x xs ih =>
    cases ys with
    | nil => simp at paths
    | cons y ys =>
      simp only [List.map_cons, List.cons.injEq, Prod.mk.injEq] at paths
      obtain ⟨⟨hl, hr⟩, tail⟩ := paths
      have fire : fires w x = fires v y := by simp only [fires, hl, hr, same]
      rw [flags, flags, fire]
      refine congrArg (List.cons _) (ih ys _ _ ?_ tail)
      intro k
      cases hx : x.lowerLeft <;> cases hy : y.lowerLeft <;>
        simp only [serve, fire, hl, hr, hx, hy] <;> split_ifs <;> first | exact same k | rfl

/-- When one strict birth occurs, an existing lower and one new lower
supply the residual doublet and the three-colour neutral. Exactly one of
the two lower assignments uses the existing single. -/
theorem one_spectator {old fresh daughter partner : ℕ} (distinct : old ≠ fresh)
    (useOnce : ({daughter, partner} : Multiset ℕ) = {old, fresh}) :
    (daughter = old ∧ partner = fresh) ∨ (partner = old ∧ daughter = fresh) := by
  have h : old ∈ ({daughter, partner} : Multiset ℕ) := by rw [useOnce]; simp
  have j : fresh ∈ ({daughter, partner} : Multiset ℕ) := by rw [useOnce]; simp
  simp at h j
  rcases h with h | h <;> rcases j with j | j <;> grind

/-- C denotes the total on a three-colour singlet, D a determinant double,
and L the remaining lower. V is the vacant reference. -/
def additive (c d l vacant : ℝ) (k : ℕ) : ℝ :=
  l + k * (c + d + vacant)

/-- The formula applies to additive readings on the three nested supports,
including a common calibration zero on the three measurements. -/
theorem equal_spacing (c d l vacant : ℝ) :
    additive c d l vacant 2 + additive c d l vacant 0 = 2 * additive c d l vacant 1 := by
  unfold additive
  push_cast
  ring

/-- A conserved additive tag assigning opposite readings to U and C+L
has one value on every charged candidate in this ladder. -/
theorem conserved_conjugate (c d l vacant u : ℝ) (k : ℕ)
    (write : d + vacant = u + l) (conjugate : u + (c + l) = 0) :
    additive c d l vacant k = l := by
  have h : c + d + vacant = 0 := by linarith
  simp [additive, h]

/-- Already very wide disjoint comparison intervals reject a purely additive
three-mass account, without any choice of absolute energy unit. -/
theorem mass_ratio_conflict (c d l vacant : ℝ)
    (positive : 0 < additive c d l vacant 0)
    (middle : additive c d l vacant 1 < 207 * additive c d l vacant 0)
    (heavy : 3477 * additive c d l vacant 0 < additive c d l vacant 2) : False := by
  linarith [equal_spacing c d l vacant]

end ReciprocalSeam.WeakReactions
