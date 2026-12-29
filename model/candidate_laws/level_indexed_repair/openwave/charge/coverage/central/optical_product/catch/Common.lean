import Mathlib.Data.Int.Basic
import Mathlib.Tactic.Ring

/-! The grant counts at X, D and B are x, d and p. Turn counts a, b, c
are signed differences from the k-X reference. The available held
summary is (k,a); opening B also exposes c through T's receipts.
All equations concern these records in their enrolled calibrations. -/
namespace OPH.OpticalCommon

def score (x d : ℤ) : ℤ := 3*x + d

/-- With B held, the reference class and excess at L suffice to read s. -/
theorem held_read {x d k a b : ℤ} (hx : 3*a = x-k+b) (hd : 3*b = d+a) :
    score x d = 3*k + 8*a := by unfold score; omega

/-- There is only one such pair in the held reference range. -/
theorem held_decode {s k a : ℤ} (lo : 0 ≤ k) (hi : k < 8) (read : s = 3*k + 8*a) :
    k = (3*s) % 8 ∧ a = (s - 3*((3*s) % 8)) / 8 := by
  have hk : k = (3*s) % 8 := by omega
  exact ⟨hk, by rw [← hk]; omega⟩

/-- The same integer can be reconstructed from L and T when B works.
The final equation also determines the independent 21-class reference. -/
theorem working_read {x d p k a b c : ℤ} (lo : 0 ≤ k) (hi : k < 21)
    (hx : 3*a = x-k+b) (hd : 3*b = d+a+c) (hb : 3*c = p+b) :
    score x d = 3*k + 8*a - c ∧ k = (x + 3*d + 8*p) % 21 := by
  unfold score; omega

/-- A function recoverable from the held (k,a) factors through s, regardless
of its working-side decoder. This does not cover extra observer records. -/
theorem factors {Y : Type*} (F : ℤ → ℤ → Y) :
    ∃ f : ℤ → Y, ∀ x d k a b : ℤ, 0 ≤ k → k < 8 →
      3*a = x-k+b → 3*b = d+a → F k a = f (score x d) := by
  refine ⟨fun s => F ((3*s) % 8) ((s - 3*((3*s) % 8))/8), ?_⟩
  intro x d k a b lo hi hx hd
  obtain ⟨hk, ha⟩ := held_decode lo hi (held_read hx hd)
  rw [hk, ha]

/-- Two equal integral readings cannot exhaust an isolated X score of 3. -/
theorem no_equal_split (u v : ℤ) (same : u = v) : u+v ≠ score 1 0 := by
  unfold score; omega

def code (x d : ℤ) : ℤ := (-score x d) % 6

/-- The recorded parity of s and the oriented ternary value of D specify
exactly one class mod six. Thus the canonical combination is additive. -/
theorem combined (x d r : ℤ) :
    (r % 2 = score x d % 2 ∧ r % 3 = (-d) % 3) ↔ r % 6 = code x d := by
  unfold code score
  omega

theorem add_codes (x d y e : ℤ) :
    code (x+y) (d+e) = (code x d + code y e) % 6 := by
  unfold code score
  rw [← Int.add_emod]
  congr 1
  ring

theorem code_standards : code 1 0 = 3 ∧ code 0 1 = 5 := by decide

/-- The compact code itself distinguishes an X grant from two equal codes. -/
theorem no_equal_codes (r : ℤ) : (r+r) % 6 ≠ code 1 0 := by
  rw [code_standards.1]
  omega

end OPH.OpticalCommon
