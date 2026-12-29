import Mathlib.Tactic

namespace OPH.PortablePacketReading

/-- Each of the two transported signs is assayed at three successive cuts.
    The four residuals use the first cut as the common reference for its flight. -/
theorem residual_identity (P N p n W : ℝ) :
    (P-p-W)-(N-n-W)+(P-N-n)-(N-P-p) = 3*(P-N) := by ring

theorem conserved (P N p n W : ℝ)
    (hp : P = p+W) (hn : N = n+W) (hrp : P = N+n) (hrn : N = P+p) :
    P = W ∧ N = W ∧ p = 0 ∧ n = 0 := by
  constructor
  · linarith
  constructor
  · linarith
  constructor <;> linarith

/-- On this finite menu the only independent additive readings are work
    and a choice of generator killed by three. -/
theorem signs_in_any_inventory {G : Type*} [AddCommGroup G] (P N p n W : G)
    (hp : P = p+W) (hn : N = n+W) (hrp : P = N+n) (hrn : N = P+p) :
    n = -p ∧ p+p+p = 0 := by
  have pos : p + W = (n+n) + W := by
    calc
      p + W = P := hp.symm
      _ = N+n := hrp
      _ = (n+n)+W := by rw [hn]; abel
  have neg : n + W = (p+p) + W := by
    calc
      n + W = N := hn.symm
      _ = P+p := hrn
      _ = (p+p)+W := by rw [hp]; abel
  have a : p = n+n := add_right_cancel pos
  have b : n = p+p := add_right_cancel neg
  have h : p + (p+p+p) = p + 0 := by
    calc
      p + (p+p+p) = (p+p)+(p+p) := by abel
      _ = n+n := by rw [b]
      _ = p := a.symm
      _ = p+0 := by simp
  have three : p+p+p = 0 := add_left_cancel h
  refine ⟨?_, three⟩
  calc
    n = (p+p+p)-p := by rw [b]; abel
    _ = -p := by rw [three]; simp

theorem resolution (P N p n W e : ℝ)
    (a : |P-p-W| ≤ e) (b : |N-n-W| ≤ e)
    (c : |P-N-n| ≤ e) (d : |N-P-p| ≤ e) : 3*|P-N| ≤ 4*e := by
  rw [abs_le] at a b c d
  rcases le_total P N with h | h
  · rw [abs_of_nonpos (sub_nonpos.mpr h)]
    linarith [a.1,b.2,c.1,d.2]
  · rw [abs_of_nonneg (sub_nonneg.mpr h)]
    linarith [a.2,b.1,c.2,d.1]

end OPH.PortablePacketReading
