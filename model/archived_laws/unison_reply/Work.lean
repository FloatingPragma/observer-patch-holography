import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Algebra.BigOperators.Group.List.Basic
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-!
# The local comparison in Unison Reply

Charges are loads minus one. A previous read h is nonzero only at a
single. The reported central value c is a proxy. The score asks what
the contact would do if taken first. Only the frozen potential identity
below follows an arbitrary sequence of actual gains.
-/

namespace UnisonReply

noncomputable section

def K (c : ℝ) := c^2 / 2
def U (h q : ℝ) := h * q^2 / 2
def cost (h k : ℝ) := (1+h+k) / 2
def score (d c h k : ℝ) := d*c - |d| * cost h k

/-- Signed gain at the first endpoint for a move toward balance. -/
def balance (d : ℝ) : ℝ := if d < 0 then 1 else if 0 < d then -1 else 0

/-- Gain f at the first endpoint, -f at the second, in score units. -/
def work (a b c h k f : ℝ) :=
  K (c+f) - K c + (U h (a+f) - U h a) + (U k (b-f) - U k b)

theorem expanded {a b h k : ℝ} (c f : ℝ) (ha : h*a = 0) (hb : k*b = 0) :
    work a b c h k f = c*f + cost h k * (f*f) := by
  unfold work K U cost
  linear_combination f * ha - f * hb

/-- Includes ties, both sign orientations, and all allowed recorded signs.
The algebra needs only the two conditions on where a read can occur. -/
theorem priority {a b h k : ℝ} (c : ℝ) (ha : h*a = 0) (hb : k*b = 0) :
    score (a-b) c h k = -|a-b| * work a b c h k (balance (a-b)) := by
  rw [expanded c _ ha hb]
  unfold score
  rcases lt_trichotomy (a-b) 0 with hn | hz | hp
  · rw [balance, if_pos hn, abs_of_neg hn]
    ring
  · simp [hz]
  · rw [balance, if_neg (not_lt.mpr hp.le), if_pos hp, abs_of_pos hp]
    ring

theorem reverse (d c h k : ℝ) : score (-d) (-c) k h = score d c h k := by
  unfold score cost
  rw [abs_neg]
  ring

theorem even_site (h q : ℝ) : U h (-q) = U h q := by
  unfold U
  ring

/-- For each of the nine input pairs take the lower or upper half of
the load sum at the first endpoint. These are precisely the two gains
of the fair split, possibly equal. -/
theorem split_moments : ∀ a b : Fin 3,
    let i := (a.val : ℤ)
    let j := (b.val : ℤ)
    let f := (i+j)/2 - i
    let g := (i+j+1)/2 - i
    f+g = -(i-j) ∧ f*f+g*g = |i-j| := by decide

/-- Minus twice the expected cost conditional on this pair going first
and using a fresh fair split. This expectation is over the spare only. -/
theorem fair_priority {a b h k : ℝ} (c f g : ℝ)
    (ha : h*a = 0) (hb : k*b = 0)
    (first : f+g = -(a-b)) (second : f*f + g*g = |a-b|) :
    score (a-b) c h k =
      -2 * ((work a b c h k f + work a b c h k g) / 2) := by
  rw [expanded _ _ ha hb, expanded _ _ ha hb]
  unfold score
  linear_combination c * first + cost h k * second

/-- The fair comparison with its moment hypotheses discharged on every
actual allowed pair. Casting signed integer gains happens after splitting. -/
theorem fair_loads (a b : Fin 3) (c h k : ℝ)
    (ha : h * ((a.val : ℝ) - 1) = 0) (hb : k * ((b.val : ℝ) - 1) = 0) :
    let i := (a.val : ℤ)
    let j := (b.val : ℤ)
    let f := (((i+j)/2 - i : ℤ) : ℝ)
    let g := (((i+j+1)/2 - i : ℤ) : ℝ)
    let x := (a.val : ℝ) - 1
    let y := (b.val : ℝ) - 1
    score (x-y) c h k =
      -2 * ((work x y c h k f + work x y c h k g) / 2) := by
  dsimp only
  apply fair_priority _ _ _ ha hb
  · rw [sub_sub_sub_cancel_right]
    exact_mod_cast (split_moments a b).1
  · rw [sub_sub_sub_cancel_right]
    exact_mod_cast (split_moments a b).2

/-- The old cost 1/2 receives opposite deviations ±x on one read,
with the minus outcome chosen to be no dearer. Requiring the smaller
cost to be exactly zero fixes the coefficient in this class only. -/
theorem half_unique (x : ℝ) (ordered : 0 ≤ x) (floor : min (1/2-x) (1/2+x) = 0) :
    x = 1/2 ∧ 1/2+x = 1 := by
  rw [min_eq_left (by linarith : (1:ℝ)/2-x ≤ 1/2+x)] at floor
  constructor <;> linarith

/-- Follow every transfer at one home in service order, with the same
old read held throughout. A later transfer need not start at a single. -/
def accumulated (h q : ℝ) : List ℝ → ℝ
  | [] => 0
  | f :: fs => U h (q+f) - U h q + accumulated h (q+f) fs

theorem telescope (h q : ℝ) (fs : List ℝ) :
    accumulated h q fs = U h (q+fs.sum) - U h q := by
  induction fs generalizing q with
  | nil => simp [accumulated]
  | cons f fs ih =>
    rw [accumulated, ih, List.sum_cons, add_assoc q f fs.sum]
    ring

theorem blank {h q : ℝ} (h0 : h*q = 0) : U h q = 0 := by
  unfold U
  linear_combination q / 2 * h0

/-- Across any finite region the frozen contribution is exactly removed
at reset. A compensating account would have to receive that same signed
amount. Nothing here constructs such an account or measures its response. -/
theorem reset_debit {ι : Type*} (s : Finset ι) (h k a b : ι → ℝ)
    (gains : ι → List ℝ) (start : ∀ i ∈ s, h i * a i = 0)
    (finish : ∀ i ∈ s, k i * b i = 0)
    (endpoints : ∀ i ∈ s, a i + (gains i).sum = b i) :
    let drift := ∑ i ∈ s, accumulated (h i) (a i) (gains i)
    let reset := ∑ i ∈ s, (U (k i) (b i) - U (h i) (b i))
    drift = (∑ i ∈ s, h i * (b i)^2 / 2) ∧ drift + reset = 0 := by
  dsimp only
  have hd : (∑ i ∈ s, accumulated (h i) (a i) (gains i)) =
      ∑ i ∈ s, U (h i) (b i) := by
    refine Finset.sum_congr rfl ?_
    intro i hi
    rw [telescope, endpoints i hi, blank (start i hi), sub_zero]
  refine ⟨hd, ?_⟩
  rw [hd, ← Finset.sum_add_distrib]
  refine Finset.sum_eq_zero ?_
  intro i hi
  rw [blank (finish i hi)]
  ring

assert_no_sorry priority
assert_no_sorry reverse
assert_no_sorry even_site
assert_no_sorry split_moments
assert_no_sorry fair_priority
assert_no_sorry fair_loads
assert_no_sorry half_unique
assert_no_sorry telescope
assert_no_sorry reset_debit

end

end UnisonReply
