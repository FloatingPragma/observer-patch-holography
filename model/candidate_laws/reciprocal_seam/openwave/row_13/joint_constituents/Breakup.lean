import Std

namespace ReciprocalSeam.ConstituentBreakup

/-- Electric work in eighteenth units, with one signed electrode per seam. -/
def work (readings : List Int) : Int := (readings.map (fun f => f*f)).sum

/-- Opening one vacant place duplicates the electric reading at that cut of
an ordered, balanced line. All other readings translate or stay fixed. -/
theorem gapWork (left right : List Int) (f : Int) :
    work (left ++ [f] ++ right) - work (left ++ right) = f*f := by
  simp [work, List.sum_append] <;> omega

/-- After the first region of charge -q, the two equal stocks in the middle
region give the successive cut fluxes -q, 0, and q. -/
theorem threeGaps (left right : List Int) (q : Int) :
    work (left ++ [-q] ++ right) - work (left ++ right) = q*q ∧
    work (left ++ [-q+q] ++ right) - work (left ++ right) = 0 ∧
    work (left ++ [-q+q+q] ++ right) - work (left ++ right) = q*q := by
  have zeroCut : -q + q = 0 := by omega
  simp only [gapWork, zeroCut, Int.neg_mul_neg, Int.zero_mul, Int.zero_add, and_self]

/-- The two new half-odd contacts exactly replace one certain odd contact.
The integer readings use a common denominator for all observer meters. -/
theorem exchangeReplacement (rest original left right unit : Int)
    (old : original = unit) (hl : 2*left = unit) (hr : 2*right = unit) :
    (rest + left + right) - (rest + original) = 0 := by omega

/-- The total of the fifteen swaps on the six-colour singlet is -3 units.
Three within-pair swaps give -1 each, so twelve equivalent cross-pair
swaps have zero mean. The arguments are scaled by the same denominator. -/
theorem groupedCrossSwap (cross unit : Int)
    (total : 3*(-unit) + 12*cross = -3*unit) : cross = 0 := by omega

end ReciprocalSeam.ConstituentBreakup
