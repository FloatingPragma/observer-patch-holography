import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring
import Mathlib.Util.AssertNoSorry

/-!
At the last 105–107 meeting on write 3 of the protected panel, let
(a,b) be the incoming loads, (x,y) the outgoing loads. Read a common
central baseline m plus the measured gain x−a. In each group the two
rows have equal weight. Group A averages the two winner directions
within each equal input. Check these hypotheses on the deliveries.

The trial energy consists of the listed terms plus a Wilson reading
with a single coefficient. It assumes all omitted work, storage and
boundary flux have zero contrasts. A residual tests this accounting
on these preparations. It does not exclude additional exchanges.
-/

namespace Thread.Balance

noncomputable section

abbrev Report := ℕ → ℕ → ℕ → ℕ → ℝ

def A (f : Report) := (f 0 0 0 0 + f 1 1 1 1) / 2
def B (f : Report) := (f 0 1 0 1 + f 1 0 1 0) / 2
def C (f : Report) := (f 0 1 1 0 + f 1 0 0 1) / 2

/-- Each feeder cost may depend on its own binary result. This covers
the feeder partner's load and electric cost with fixed offsets.
Before and after charges can enter with either sign. -/
structure Homes where
  inLeft : ℕ → ℝ
  inRight : ℕ → ℝ
  outLeft : ℕ → ℝ
  outRight : ℕ → ℝ
  feedLeft : ℕ → ℝ
  feedRight : ℕ → ℝ

/-- F and G allow separate joint costs of the incoming and outgoing
pair. No term here sees the entire transition except the gain meter. -/
def account (h : Homes) (F G : ℕ → ℕ → ℝ) (g : ℝ → ℝ) (m e : ℝ) : Report :=
  fun a b x y => h.inLeft a + h.inRight b + h.outLeft x + h.outRight y +
    h.feedLeft a + h.feedRight b + F a b + G x y + e * g (m + ((x : ℝ) - a))

/-- The Wilson contrasts v and w are independently measured group
mean differences B−A and C−B. The free coefficient is k. -/
def BA (f : Report) (k v : ℝ) := B f - A f + k * v
def CB (f : Report) (k w : ℝ) := C f - B f + k * w

def gap (g : ℝ → ℝ) (m : ℝ) := (g (m + 1) + g (m - 1)) / 2 - g m

theorem midpoint (g : ℝ → ℝ) (m : ℝ)
    (strict : g m < (g (m + 1) + g (m - 1)) / 2) : 0 < gap g m :=
  sub_pos.mpr strict

def electric (x : ℝ) := x^2 / 12

theorem quadratic (m : ℝ) : gap electric m = 1 / 12 := by
  unfold gap electric
  ring

theorem stay (h : Homes) (g : ℝ → ℝ) (m e k v : ℝ) :
    BA (account h 0 0 g m e) k v = k * v := by
  norm_num [BA, A, B, account]
  ring

theorem exchange (h : Homes) (F G : ℕ → ℕ → ℝ) (g : ℝ → ℝ) (m e k w : ℝ) :
    CB (account h F G g m e) k w = e * gap g m + k * w := by
  norm_num [CB, C, B, account, gap, sub_eq_add_neg]
  ring

theorem eliminate (h : Homes) (g : ℝ → ℝ) (m e k v w : ℝ) :
    v * CB (account h 0 0 g m e) k w - w * BA (account h 0 0 g m e) k v =
      v * (e * gap g m) := by
  rw [stay, exchange]
  ring

/-- A positive lower bound on the larger absolute residual for every
real Wilson coefficient, including coefficients of either sign. -/
theorem floorBound (h : Homes) (g : ℝ → ℝ) (m e k v w : ℝ)
    (hv : v ≠ 0) (he : 0 < e) (hg : 0 < gap g m) :
    let f := account h 0 0 g m e
    |v| * (e * gap g m) / (|v| + |w|) ≤ max |BA f k v| |CB f k w| := by
  let f := account h 0 0 g m e
  let R := max |BA f k v| |CB f k w|
  apply (div_le_iff₀ (add_pos_of_pos_of_nonneg (abs_pos.mpr hv) (abs_nonneg w))).mpr
  calc
    _ = |v * (e * gap g m)| := by rw [abs_mul, abs_of_pos (mul_pos he hg)]
    _ = |v * CB f k w + -(w * BA f k v)| := by
      rw [← sub_eq_add_neg, eliminate]
    _ ≤ |v * CB f k w| + |-(w * BA f k v)| := abs_add_le _ _
    _ ≤ |v| * R + |w| * R := by
      rw [abs_neg, abs_mul, abs_mul]
      exact add_le_add (mul_le_mul_of_nonneg_left (le_max_right _ _) (abs_nonneg _))
        (mul_le_mul_of_nonneg_left (le_max_left _ _) (abs_nonneg _))
    _ = R * (|v| + |w|) := by ring

theorem cannotClose (h : Homes) (g : ℝ → ℝ) (m e k v w : ℝ)
    (hv : v ≠ 0) (he : 0 < e) (hg : 0 < gap g m) :
    let f := account h 0 0 g m e
    ¬ (BA f k v = 0 ∧ CB f k w = 0) := by
  dsimp only
  rintro ⟨a,b⟩
  have eq := eliminate h g m e k v w
  rw [a, b, mul_zero, mul_zero, sub_zero] at eq
  exact mul_ne_zero hv (mul_pos he hg).ne' eq.symm

/-- The exchange test survives arbitrary pair costs. -/
theorem nonnegativeWilson (h : Homes) (F G : ℕ → ℕ → ℝ) (g : ℝ → ℝ)
    (m e k w : ℝ) (he : 0 < e) (hg : 0 < gap g m) (hk : 0 ≤ k) (hw : 0 ≤ w) :
    0 < CB (account h F G g m e) k w := by
  rw [exchange]
  exact add_pos_of_pos_of_nonneg (mul_pos he hg) (mul_nonneg hk hw)

theorem unitWilson (h : Homes) (F G : ℕ → ℕ → ℝ)
    (m e w : ℝ) (hw : 0 < e / 12 + w) :
    0 < CB (account h F G electric m e) 1 w := by
  rw [exchange, quadratic, one_mul, ← mul_div_assoc, mul_one]
  exact hw

assert_no_sorry midpoint
assert_no_sorry quadratic
assert_no_sorry stay
assert_no_sorry exchange
assert_no_sorry eliminate
assert_no_sorry floorBound
assert_no_sorry cannotClose
assert_no_sorry nonnegativeWilson
assert_no_sorry unitWilson

end
end Thread.Balance
