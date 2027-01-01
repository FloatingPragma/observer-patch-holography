# Can B date its third issue within a local gap?

**2a and 2b.** On the [bounded 202 four-train comparison](../period_bounds/README.md), register B (65155) can put its operation 54 at either **3% or 51%** of the interval from receipt 27 to receipt 28 on mask 28. Both assignments preserve all reported orders, including dispatches, and even the same autonomous quantum pointer at every entry in B’s book. An independent bound on delay, clock winding or energy could distinguish the assignments.

## What the books fix

On mask 28, B receives credit 27 on operation 51, issues through local doors 2, 0, 1 and receives credit 28 on operation 55. The C mark stays at 21 through the three issues. B’s own book records their order. It gives no measured duration for an issue. The question matters to a timing proposal that requires the last of the three issues to be later than halfway through this gap.

Use the four original C-on trains, both monitor registrations on matching preparations. Take the constraints from all 85 books at rotation 1, including strict local order, every internal payment matched by directed ordinal, and each delivered positive mark. The [checker](check.py) verifies **4,845 entries and 2,109 internal payments per trial**. Only the retained windows enter the test.

## Which flight restrictions change the answer?

For this comparison alone give A, B and C uniform local receipt intervals δ, each divided into 100 parts. Keep their respective receipt dates across the four trials. Other readers can have unequal gaps repeating every twelve receipts. Require just enough room between B’s preceding receipt and the addressed delivery for the jth issue to occur at j hundredths of δ. Reserve another 48 hundredths for a third issue. The [integer construction](../period_bounds/check.py) finds dates with these margins. Issue blocks at other readers fit strictly after their preceding receipt and before any addressed receipt. Initial issues can precede all receipts.

The first two witnesses keep every receipt and every other issue at the same assigned date. Move only operation 54 on mask 28 from 3 to 51 hundredths after receipt 27. Check all local and directed inequalities again. These assignments are possible descriptions of the named records. The units and the use of a shared ordering coordinate in the calculation do not install a clock in the repair.

**Repeat the shift.** On mask 28, B’s operations 6, 30, 54 are the third issues after receipts 3, 15, 27. U at (−1,1) records them on its receipts 1, 13, 25. Assume repeating twelve-receipt gaps on B and U. Then wait plus flight advances by the difference of their periods on each repeat. Moving only the last issue by 0.48δ would require the second difference of the three flights to change by −0.48δ. Equal flight on the three contacts would rule out that isolated shift.

Instead move all three issues together. The checker adds two more witnesses. Each internal payment in every witness has flight greater than 0.0815δ. The three indicated flights are equal within each of the following schedules.

| Witness | B waits on these three | Flights to U |
|---|---:|---:|
| First | 0.03δ | 0.5616δ |
| Third, same receipt dates as first | 0.51δ | 0.0816δ |
| Fourth, same A, B, C receipt dates as first | 0.03δ | 0.0816δ |

Comparing the last two, U’s three receipt dates move by 0.48δ, and some other neighbours’ dates change too. Thus even knowing the three flights exactly would leave both waits possible without another restriction. No listed flight time is a measurement.

**A separate check on mask 19.** Put Y=(−1,−1), Z=(−2,−1) and V=(0,1). B’s operations 5 and 18 come first after credit 3 and third after credit 9. Call their waits w₃,w₉. All witnesses take w₃=0.01δ and w₉=0.03δ. Let f(X,j) be the flight of X’s operation j. The books give A3 → Y4 → Z2 before Z4 reached by B5, and B18 → U8 before U9 → V8 before V9 → A9. These are credits except for the two issues B5 and B18. Since A9−A3=B9−B3 in our assignments, adding the inequalities gives

    f(B,5) > f(A,8) + f(Y,8) + f(B,18) + f(U,18) + f(V,17) + w₉ − w₃.

Equal flight on these six contacts would require w₃−w₉ greater than four flights. It excludes all four datings. This check distinguishes the assumption of a common transit time across contacts from repeatability on one contact.

## Why a phase observation at that entry can still agree

For an explicit alternative, supply an autonomous 48-position quantum pointer at B. Write T=12δ. Give it energies 25 j h/T for j=0,…,47 and equal amplitudes at its origin. A time δ/100 advances by one orthogonal Fourier position because 25/(12·100)=1/48. A receipt interval advances by 100 positions, or four modulo 48. The shift of 48 positions between the two proposed dates is a full period of this pointer. Its entire quantum state agrees at the two dates. This holds even for phase-sensitive tests on this pointer.

A common fixed readout of its position predicts the local direction and side at each specified entry. Start the pointer at positions 0, −12, 12 and 24 respectively at the first receipt in masks 19, 22, 25 and 28. At receipt c use the starting position plus 4(c−1), and for each subsequent issue add its rank in the issue block. The reader checks that every reused position has the same operation and side. The clock reports from other readers remain external checks. This predictor is queried on the listed events. It does not decide when a payment will happen, reproduce the other readers or identify the physical energy of B.

Thus even an exact internal phase sample needs a bound on the number of complete turns it could have missed. A different clock that resolves the two times, an intermediate observation tied to another event, or a bound incompatible with the extra winding would supply new information.

A [dimension-independent bound](energy/README.md) gives a concrete test. Four sharp operations from 51 through 54 under a single autonomous Hamiltonian require Eτ/h > 1 where τ is their span and E is mean energy above ground. An independent upper bound Eδ/h ≤ 2 would locate operation 54 after halfway. The high-energy pointer above would itself be excluded.

Run `python -IBS check.py` here with Python 3.11 or later.
