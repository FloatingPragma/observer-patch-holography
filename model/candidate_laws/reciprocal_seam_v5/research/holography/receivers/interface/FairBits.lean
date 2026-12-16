import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Logic.Equiv.Sum
import Mathlib.Data.Fintype.BigOperators
import Mathlib.Data.Fintype.Prod
import Mathlib.Data.Fintype.Pi
import Mathlib.Util.AssertNoSorry

/-!
# Fresh odd placements visible in later public comparisons

Fix a service order compatible with local orders, and a uniform tape with
one bit per service (ignored at non-ties). A tag selects one centre or none
before looking at the current bit. Its index may depend on all previous
comparisons. The decoder reads the canonical orientation, complementing the
bit if its witness is the opposite end. These are sharp primary comparisons.
No assertion about entropy of a fixed pseudorandom replay is needed.
-/

set_option autoImplicit false

namespace ReciprocalSeamV5.Interface

/-- Before their first odd comparison, two initially single peers cannot
both be selected at the same service. -/
theorem noDoubleFirst (x y : ℕ) (hx : x = 1) (hy : y = 1)
    (odd : x + y = 1 ∨ x + y = 3) : False := by omega

/-- At the next local service, either observed end determines the bit
uniquely, given the common total and which end was observed. -/
theorem nextLoad (s a b : ℕ) (hs : s = 1 ∨ s = 3) (ha : a ≤ 1) (hb : b ≤ 1)
    (obs : s / 2 + a = s / 2 + b ∨ s - (s / 2 + a) = s - (s / 2 + b)) :
    a = b := by omega

abbrev ServiceTape (n : ℕ) := Fin n → Bool

/-- Each vector has probability at most 2^(-#C). Since the vectors partition
the tapes into 2^#C fibres, equality holds for every vector. The decoder can
factor through the public transcript. -/
theorem adaptiveBound {n : ℕ} {C : Type*} [Fintype C] [DecidableEq C]
    (tag : ServiceTape n → Fin n → Option C) (read : ServiceTape n → C → Bool)
    (predict : ∀ u v i, (∀ j : Fin n, j < i → u j = v j) → tag u i = tag v i)
    (cover : ∀ u c, ∃ i, tag u i = some c)
    (truth : ∀ u i c, tag u i = some c → read u c = u i) (value : C → Bool) :
    Fintype.card {u : ServiceTape n // read u = value} * 2 ^ Fintype.card C ≤ 2 ^ n := by
  classical
  let fill : ({u : ServiceTape n // read u = value} × (C → Bool)) → ServiceTape n :=
    fun z i => match tag z.1.val i with
      | none => z.1.val i
      | some c => z.2 c
  have inj : Function.Injective fill := by
    intro u v eq
    have first : u.1 = v.1 := by
      apply Subtype.ext
      funext i
      suffices h : ∀ k : ℕ, ∀ j : Fin n, j.val = k → u.1.val j = v.1.val j from h _ i rfl
      intro k
      induction k using Nat.strong_induction_on with
      | h k ih =>
        intro j hj
        have same := predict u.1.val v.1.val j (fun a lt => ih a.val (by omega) a rfl)
        cases ht : tag u.1.val j with
        | none =>
          have ht' := same.symm.trans ht
          simpa only [fill, ht, ht'] using congrFun eq j
        | some c =>
          have ht' := same.symm.trans ht
          exact (truth _ _ _ ht).symm.trans
            ((congrFun (u.1.property.trans v.1.property.symm) c).trans (truth _ _ _ ht'))
    refine Prod.ext first ?_
    funext c
    obtain ⟨i, h⟩ := cover u.1.val c
    have hv : tag v.1.val i = some c := by rw [← first]; exact h
    simpa only [fill, h, hv] using congrFun eq i
  simpa only [ServiceTape, Fintype.card_prod, Fintype.card_fun, Fintype.card_bool,
    Fintype.card_fin] using Fintype.card_le_of_injective fill inj

/-- Predictable selections give exactly the uniform joint distribution, even
when the selected service indices vary across public histories. -/
theorem adaptiveFair {n : ℕ} {C : Type*} [Fintype C] [DecidableEq C]
    (tag : ServiceTape n → Fin n → Option C) (read : ServiceTape n → C → Bool)
    (predict : ∀ u v i, (∀ j : Fin n, j < i → u j = v j) → tag u i = tag v i)
    (cover : ∀ u c, ∃ i, tag u i = some c)
    (truth : ∀ u i c, tag u i = some c → read u c = u i) (value : C → Bool) :
    Fintype.card {u : ServiceTape n // read u = value} * 2 ^ Fintype.card C = 2 ^ n := by
  have bound := adaptiveBound tag read predict cover truth
  refine le_antisymm (bound value) ?_
  by_contra! bad
  have strict := Finset.sum_lt_sum (s := Finset.univ) (fun x _ => bound x)
    ⟨value, Finset.mem_univ _, bad⟩
  have partition := Fintype.card_congr (Equiv.sigmaFiberEquiv read)
  rw [Fintype.card_sigma] at partition
  rw [← Finset.sum_mul, partition, Finset.sum_const, Finset.card_univ, Nat.nsmul_eq_mul] at strict
  simp only [ServiceTape, Fintype.card_fun, Fintype.card_bool, Fintype.card_fin] at strict
  rw [Nat.mul_comm] at strict
  exact Nat.lt_irrefl _ strict

assert_no_sorry adaptiveFair
assert_no_sorry noDoubleFirst
assert_no_sorry nextLoad
assert_no_sorry adaptiveBound

end ReciprocalSeamV5.Interface
