import Lean

/-!
A blank and a tag can have different integer inventories, including holes.
C counts colour singles. N counts all singles and twice each determinant.
Six times hypercharge is 5 C − 3 N in the common weak frame.
-/
namespace ReciprocalSeam.LoadBalance

def sixY (n c : Int) : Int := 5*c - 3*n

/-- Sharp differences, with either sign of the load change allowed. -/
theorem inventory (n c m b : Int) (h : sixY n c - sixY m b = -3) :
    ∃ k : Int, n-m = 1+5*k ∧ c-b = 3*k ∧ (n-c)-(m-b) = 1+2*k := by
  unfold sixY at h
  exact ⟨(c-b)/3, by omega⟩

/-- A sharp change of hypercharge precludes an unchanged local load. -/
theorem no_equal_load (n c m b : Int) (h : sixY n c - sixY m b = -3) :
    n ≠ m := by
  obtain ⟨k, hk, _⟩ := inventory n c m b h
  omega

/-- Average this inequality to bound the second moment even at zero mean. -/
theorem square_bound (n c m b : Int) (h : sixY n c - sixY m b = -3) :
    4 ≤ (n-m)*(n-m) + 3*(n-m) := by
  obtain ⟨k, hk, _⟩ := inventory n c m b h
  have hn : 0 ≤ (n-m-1)*(n-m+4) := by
    by_cases h0 : k ≥ 0
    · exact Int.mul_nonneg (by omega) (by omega)
    · exact Int.mul_nonneg_of_nonpos_of_nonpos (by omega) (by omega)
  grind

/-- A fifth-root turn gives the same relative factor on every supported
matrix entry. The period is the only property needed from the turn. -/
theorem common_factor {T : Type} (f : Int → T)
    (period : ∀ i j, (i-j)%5 = 0 → f i = f j)
    (n c m b t : Int) (h : sixY n c - sixY m b = -3) :
    f (t*(n-m)) = f t := by
  obtain ⟨k, hk, _⟩ := inventory n c m b h
  apply period
  have he : t*(n-m)-t = 5*(t*k) := by rw [hk]; grind
  rw [he]
  omega

/-- A common exposure of the two arms cancels on each complete history. -/
theorem closed (a b a' b' t : Int) (same : a+b = a'+b') :
    t*(a-a') + t*(b-b') = 0 := by grind

/-- Conditional pulses with different angles measure a relative exposure. -/
theorem selective (a b a' b' s t : Int) (same : a+b = a'+b') :
    s*(a-a') + t*(b-b') = (s-t)*(a-a') := by grind

end ReciprocalSeam.LoadBalance
