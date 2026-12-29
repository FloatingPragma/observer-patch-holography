import Mathlib.Data.ZMod.Basic
import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum

/-! Two calibrations of restored optical cycles. Inputs are counts per 21 grants
with B open. L has unit gain; g is the total gain of T and U (identical columns
on these restored cycles); n is the gain at N. The reference with B held gave
3/8 per grant at X and 1/8 at D. No response here is assumed to be electric. -/

namespace OPH.OpticalHalves

/-- Open-aperture response per grant: counts at L, at each of T and U, and at N. -/
noncomputable def reading (l t r : ℕ) (g n : ℝ) : ℝ :=
  (l + t * g + r * n) / 21

noncomputable def atX := reading 8 1 3
noncomputable def atD := reading 3 3 9
noncomputable def atB := reading 1 8 3

/-- Calibration of X alone, even if N is admitted as a second unknown. -/
theorem preserve_x (g n : ℝ) : atX g n = 3/8 ↔ g + 3*n = -1/8 := by
  unfold atX reading
  constructor <;> intro h <;> norm_num at h ⊢ <;> linarith

/-- The held D reading survives *every* such calibration. B reads minus the
N gain, so D alone cannot determine whether B contributes to a half. -/
theorem held_readings {g n : ℝ} (anchor : atX g n = 3/8) :
    atD g n = 1/8 ∧ atB g n = -n := by
  have h := (preserve_x g n).mp anchor
  unfold atD atB reading
  constructor <;> norm_num <;> linarith

/-- With N grounded, preserving X fixes the combined T/U gain and both
predicted responses. Separating gains of T and U requires another count. -/
theorem one_free_gain {g : ℝ} (anchor : atX g 0 = 3/8) :
    g = -1/8 ∧ atD g 0 = 1/8 ∧ atB g 0 = 0 := by
  have h := (preserve_x g 0).mp anchor
  have hr := held_readings anchor
  exact ⟨by linarith, hr.1, by simpa using hr.2⟩

/-- L alone gives the same reading for X and two D+B batches. -/
theorem raw_equality : 2 * (atD 0 0 + atB 0 0) = atX 0 0 := by
  norm_num [atX, atD, atB, reading]

/-- The same batch differs by −1/8 from X after the one-gain calibration. -/
theorem doubled_difference {g : ℝ} (anchor : atX g 0 = 3/8) :
    2 * (atD g 0 + atB g 0) - atX g 0 = -1/8 := by
  obtain ⟨_, hd, hb⟩ := one_free_gain anchor
  rw [anchor, hd, hb]
  norm_num

/-- Even allowing differences and repeated preparations, the integral span
of all three calibrated per-grant responses misses one half of X. -/
theorem no_integer_half {g : ℝ} (anchor : atX g 0 = 3/8) (i j k : ℤ) :
    (i : ℝ)*atX g 0 + (j : ℝ)*atD g 0 + (k : ℝ)*atB g 0 ≠ atX g 0 / 2 := by
  obtain ⟨_, hd, hb⟩ := one_free_gain anchor
  rw [anchor, hd, hb]
  intro h
  have he : (2:ℝ) * (3*(i:ℝ) + (j:ℝ)) = 3 := by linarith
  have hi : 2 * (3*i+j) = 3 := by exact_mod_cast he
  omega

/-- With N available, a half is compatible with the same X standard at
exactly one pair of gains. Each of T and U individually remains unidentified. -/
theorem calibrations_giving_half (g n : ℝ) :
    (atX g n = 3/8 ∧ atD g n + atB g n = atX g n / 2) ↔
      (g = 1/16 ∧ n = -1/16) := by
  constructor
  · rintro ⟨anchor, half⟩
    have h := (preserve_x g n).mp anchor
    obtain ⟨hd, hb⟩ := held_readings anchor
    rw [anchor, hd, hb] at half
    constructor <;> linarith
  · rintro ⟨rfl, rfl⟩
    norm_num [atX, atD, atB, reading]

theorem counterexample_readings :
    atX (1/16) (-1/16) = 3/8 ∧ atD (1/16) (-1/16) = 1/8 ∧
      atB (1/16) (-1/16) = 1/16 := by
  norm_num [atX, atD, atB, reading]

/-! Unframed setup. Compare two copies of a grant batch (x,d,p) at X,D,B
against one X grant. The instrument's future-word decoder supplies equal
closing holdings and ready doors; this gives the full-turn equations below.
Here a,b,c are signed excess turn counts at X,D,B. L counts a additional
setup receipts and T counts c. No conversion of counts to real gains enters. -/

/-- Matching the future forces an odd excess of setup receipts at T, even
if L's setup differs and even for integer differences of preparations.
The first two working balances already suffice. -/
theorem odd_t_count {x d a b c : ℤ}
    (hx : 3*a = 2*x-1+b) (hd : 3*b = 2*d+a+c) : Odd c := by
  refine ⟨4*a-3*x-d+1, ?_⟩
  omega

/-- If L's setup also ties and admissions are nonnegative, the single batch
is D+B or four B. Doubling gives respectively one or three extra T receipts. -/
theorem nonnegative_ties {x d p a b c : ℤ}
    (nx : 0 ≤ x) (nd : 0 ≤ d) (np : 0 ≤ p)
    (hx : 3*a = 2*x-1+b) (hd : 3*b = 2*d+a+c) (hb : 3*c = 2*p+b)
    (tied : a = 0) :
    (x=0 ∧ d=1 ∧ p=1 ∧ c=1) ∨ (x=0 ∧ d=0 ∧ p=4 ∧ c=3) := by
  omega

/-- Holding B prevents even a future-only tie for a doubled batch. L's
initial count is unrestricted. -/
theorem held_b_has_no_future_tie {x d a b : ℤ}
    (hx : 3*a = 2*x-1+b) (hd : 3*b = 2*d+a) : False := by
  omega

/-- Two separately chosen four-score batches may differ. Full-turn balance
then forces L to tie and T to report at least one extra setup receipt.
Different batches give exactly two; their T parity alone misses that case. -/
theorem two_half_scores {x d p x' d' p' a b c : ℤ}
    (nx : 0 ≤ x) (nd : 0 ≤ d) (np : 0 ≤ p)
    (nx' : 0 ≤ x') (nd' : 0 ≤ d') (np' : 0 ≤ p')
    (first : 8*x+3*d+p=4) (second : 8*x'+3*d'+p'=4)
    (hx : 3*a=x+x'-1+b) (hd : 3*b=d+d'+a+c) (hb : 3*c=p+p'+b) :
    a=0 ∧ c=3-d-d' ∧ 1≤c ∧ c≤3 ∧
      ((x≠x' ∨ d≠d' ∨ p≠p') → c=2) := by
  have ha : a=0 := by linarith
  have x0 : x=0 := by omega
  have x0' : x'=0 := by omega
  have db : d≤1 := by omega
  have db' : d'≤1 := by omega
  have eq : c=3-d-d' := by linarith
  omega

/-! General comparison with k reference grants at X. Reversing the comparison
negates the signed excess turn counts. The setup and future clocks still
refer to the same receiving registers. -/

/-- L's cyclic position k together with T's signed excess c recovers the
D-plus-X funding parity. In fact c gives the entire unwrapped multiple of 21. -/
theorem open_reconstruction {x d p k a b c : ℤ}
    (hx : 3*a=x-k+b) (hd : 3*b=d+a+c) (hb : 3*c=p+b) :
    x+3*d+8*p = k+21*c ∧ (x+d)%2 = (k+c)%2 := by
  have exact_count : x+3*d+8*p = k+21*c := by linarith
  have even_diff : x+d-(k+c) = 2*(a+b-c) := by linarith
  exact ⟨exact_count, by omega⟩

/-- With B held, there is no T excess to supply. The modulo-eight
position of the future suffices for the same funding parity. -/
theorem held_reconstruction {x d k a b : ℤ}
    (hx : 3*a=x-k+b) (hd : 3*b=d+a) :
    x+3*d = k+8*b ∧ (x+d)%2 = k%2 := by
  have exact_count : x+3*d = k+8*b := by linarith
  exact ⟨exact_count, by omega⟩

/-- No nonzero additive binary reading can be obtained from a 21-position
future clock alone. A nonlinear partition of its positions is unrestricted. -/
theorem open_clock_binary (f : ZMod 21 →+ ZMod 2) : f=0 := by
  ext i
  have source : ∀ x : ZMod 21, (21:ℕ) • x = 0 := by decide
  have target : ∀ x : ZMod 2, (21:ℕ) • x = x := by decide
  change f i = 0
  calc f i = (21:ℕ) • f i := (target _).symm
       _ = f ((21:ℕ) • i) := (f.map_nsmul i 21).symm
       _ = 0 := by rw [source i, map_zero]

private theorem generatedByOne {m : ℕ} [NeZero m] (f : ZMod m →+ ZMod 2) (i : ZMod m) :
    f i = i.val • f 1 := by
  calc f i = f (i.val • (1 : ZMod m)) := by simp [nsmul_eq_mul]
       _ = i.val • f 1 := f.map_nsmul _ _

/-- The eight-position clock has exactly one nonzero additive binary
reading, ordinary reduction to parity. -/
theorem held_clock_binary (f : ZMod 8 →+ ZMod 2) (nonzero : f ≠ 0) :
    f = (ZMod.castHom (by decide : 2 ∣ 8) (ZMod 2)).toAddMonoidHom := by
  let reduction := (ZMod.castHom (by decide : 2 ∣ 8) (ZMod 2)).toAddMonoidHom
  have bits : ∀ z : ZMod 2, z = 0 ∨ z = 1 := by decide
  have one : f 1 = 1 := by
    rcases bits (f 1) with zero | unit
    · exfalso
      apply nonzero
      ext i
      change f i = 0
      rw [generatedByOne f i, zero, nsmul_zero]
    · exact unit
  change f = reduction
  ext i
  rw [generatedByOne f i, generatedByOne reduction i, one]
  simp [reduction]

end OPH.OpticalHalves
