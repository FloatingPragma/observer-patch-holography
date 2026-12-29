# Two native operations can change the order of receipts and still commute on every ring opening

On a prepared Level 202 ring, give one grant at A, wait for its catcher to receive it, then give one grant at B on the same bank. Reverse the order on a matched copy. All six ring doors and holdings carry forward between grants. Exterior stations keep their receipts and remain held, even if the first catcher could pay another job. Only a ring station with a payable task can advance. There is one moving surplus at a time. [Original single-grant preparation and clocks](../../../../photon/static_response/mass_support/one_grant/README.md)

**2a, 2b · Which observer can tell the orders apart?** Take A = 32670721 and B = 33358336. On enrolled opening 55 (zero-based), observer 33363969 sees 33360896 on credit 1 and 33358336 on credit 2. Reversing A and B reverses those payers. This observer receives no admission in either trial.

| Paid comparison | Result over all 4,800 paired exposures on each mounting |
|---|---:|
| Any directed contact has a different number of payments | 0 |
| Any terminal ready door differs | 0 |
| At least one station has a different ordered book | 2,679 |
| A station other than A or B sees a different **incoming payer order** | 768 |

All 15 distinct source pairs run in both orders on each of the same 320 recurring openings. The [checker](orders.py) matches the tickets on both ends of every contact, then verifies each complete stage against the previously measured single-source map, applied to the actual opening left by the preceding stage. Each source acts by a permutation of the 320 openings. These permutations commute on the whole set. This includes the 237 of 320 openings per neighbouring source pair whose science words distinguish the orders. Complete Level 1 and Level 202 collar widths four and six reproduce the comparisons. [Native acquisition](acquire.py) · [Level 202 books](orders202.json.gz) · [Level 1 books](orders1.json.gz)

**What follows for a possible phase?** Suppose a payment on each directed contact $e$ contributes a stationary scalar factor $z_e$ of modulus one, common to the two grants. The product on either complete exposure is $\prod_e z_e^{N_e}$. The measured counts $N_e$ agree separately on every directed contact. The phase ratio for the two source orders is therefore **exactly one**, even with arbitrary phases on opposite doors. Changing site phase conventions preserves the equality. Thus this assignment cannot turn the observed order distinction into a nontrivial central phase. There was no coherent recombination in these trials. Internal matrix actions, source-dependent couplings and phases that change with past traffic require their own common-reference measurements.

Run `python3 -IBS orders.py` to verify the archives and `python -IB acquire.py` in the project environment to repeat the native acquisition.
