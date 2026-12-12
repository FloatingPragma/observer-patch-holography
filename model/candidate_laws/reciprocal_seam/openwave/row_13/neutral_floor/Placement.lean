import Std

set_option autoImplicit false

namespace OPH.NeutralPlacement

/-- Three summed distance inequalities for a vertex outside a given triple. -/
theorem one_outside (ab ac bc ax bx cx : Int)
    (hab : ab ≤ ax + bx + 1)
    (hac : ac ≤ ax + cx + 1)
    (hbc : bc ≤ bx + cx + 1) :
    ab + ac + bc ≤ 2 * (ax + bx + cx) + 3 := by omega

/-- The rounded cross-sum into a triple from the six other sites. -/
theorem six_outside (a x₁ x₂ x₃ x₄ x₅ x₆ : Int)
    (h₁ : a ≤ 2*x₁+3) (h₂ : a ≤ 2*x₂+3) (h₃ : a ≤ 2*x₃+3)
    (h₄ : a ≤ 2*x₄+3) (h₅ : a ≤ 2*x₅+3) (h₆ : a ≤ 2*x₆+3) :
    3*a - 9 ≤ x₁ + x₂ + x₃ + x₄ + x₅ + x₆ := by omega

/-- The first and second triple cutoffs on the 4,1,1 comparison. -/
theorem even_cutoffs (a b c ab ac inner cross limit : Int)
    (ha : inner ≤ a) (hb : inner ≤ b) (hc : inner ≤ c)
    (hab : cross ≤ ab) (hac : cross ≤ ac)
    (htri : 3*a - 9 ≤ ab + ac)
    (live : 2*a + 8*(b+c) + ab + ac ≤ limit) :
    5*a ≤ limit - 16*inner + 9 ∧
    8*b ≤ limit - 10*inner - 2*cross ∧
    8*c ≤ limit - 10*inner - 2*cross := by omega

/-- In the equal comparison choose A with least inner sum. -/
theorem equal_cutoffs (a b c ab ac bc inner cross limit : Int)
    (ha : inner ≤ a) (hb : a ≤ b) (hc : a ≤ c)
    (hab : cross ≤ ab) (hac : cross ≤ ac) (hbc : cross ≤ bc)
    (htri : 3*a - 9 ≤ ab + ac)
    (live : 9*(a+b+c) + ab + ac + bc ≤ limit) :
    12*a ≤ limit - 18*inner - cross + 9 ∧
    27*a ≤ limit - 3*cross ∧
    9*b ≤ limit - 18*inner - 3*cross ∧
    9*c ≤ limit - 18*inner - 3*cross := by omega

/-- Once A is fixed, both individual scores and their ordered pair
    must fit in the remaining budget. -/
theorem pair_bound (b c floor budget : Int)
    (hb : floor ≤ b) (order : b ≤ c) (live : b + c ≤ budget) :
    b ≤ budget - floor ∧ c ≤ budget - floor ∧
    2*b ≤ budget ∧ c ≤ budget - b := by omega

/-- Transport a certified error on all pair contributions into the gap.
    Values use any common denominator. -/
theorem robust (initial floor actual slack : Int)
    (positive : initial + slack < floor)
    (measured : floor ≤ actual + slack) : initial < actual := by omega

end OPH.NeutralPlacement
