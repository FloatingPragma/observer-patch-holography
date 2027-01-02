# Exact admission counts from a single meter

**2a and 2b · OW-26 and OW-27 · bounded Level 202 opening 1486.** Can 38 alone recover both amounts bought at 3 and 10? **Yes, with one additional response from a known launch.** The laboratory finishes the exposure, clears, and runs a fixed sequence of purchases. The meter uses the order of payers on its own receipts. Observer 21 can perform the same experiment independently. Neither needs purchase dates, intermediate notices of clearance or another observer's book.

[Native comparison](PROBES.md) · [Shared facts](FACTS.md) · [Exact replay](single.py) · [Passive limits](ADMISSIONS.md) · [Opening and local payments](../standalone.py)

## What to measure

Use either command and either fixed intake priority. Keep the [admission conditions](ADMISSIONS.md#what-the-observer-receives). The exposure can buy arbitrary nonnegative integer amounts at 3 and 10 and must finish at clearance. The **probe** buys one unit at a time and clears after each. For $i=0,\ldots,999$ buy at **3** if $i^2\bmod131<65$, otherwise at **10**. This buys 604 at 3 and 396 at 10. The order was chosen by searching the finite payment rule.

Mark a receipt one when the opposite meter pays and zero otherwise. Write $p,q$ for the numbers of ones and zeros. The same probe gives these counts from every allowed clearance.

| Meter | One from | Zero from | Probe $(p,q)$ | Receipts | Prefix to read |
|---|---:|---:|---:|---:|---:|
| 38 | 21 | 23 | (78, 138) | 216 | **209** |
| 21 | 38 | 8 | (72, 162) | 234 | **197** |

Every probe restores all eight next doors and working balances. It advances real local counters and leaves entries on the books. Only the payment response is restored. The counts alone are constant, but each of the **2,080** possible starting clearances has a distinct indicated prefix. The table in the replay translates that prefix directly into two corrections for earlier purchases.

## Exact rule

At 38 let $(x,y)$ be the purchases at $(3,10)$. At 21 use $(10,3)$. Write $(A_0,B_0)$ and $(A_1,B_1)$ for the corrections at the two boundaries, in ninths of a unit. The lookup uses command zero as its reference. At that launch use $(0,0)$. At command one use $(-9,9)$ for 38 or $(9,-9)$ for 21. For exposure counts alone report

$$
 x=\frac{144p-42q+A_0-A_1}{9},\qquad
 y=\frac{-64p+62q+B_0-B_1}{9}.
$$

* **Known launch.** Read the final correction from one probe immediately after the exposure.
* **Unknown initial clearance.** Run a probe before the exposure and one after it, on the same copy. Keep the two numbers from the first lookup. They also apply when the first probe finishes. The final lookup supplies the other two numbers.
* **No internal boundary marks.** Give the observer just the outer limits of the whole recording and which protocol was used. The final probe occupies the last 216 receipts at 38 or 234 at 21. Read its indicated prefix within that suffix. The optional first probe starts at the first receipt. Apply the formula to the **whole** recording and subtract $(604,396)$ in donor order $(3,10)$ once per probe. This works even when the exposure gives no receipts. If the probe start is marked instead, the meter can report after its indicated number of receipts without waiting for a finish signal. The laboratory must complete the probe for the restoration claim.

## Why this determines the purchases

Start at command zero and extend the [two discrepancy sums](ADMISSIONS.md#construct-the-estimate) on each single purchase. The increment is $(144p-42q-9x,-64p+62q-9y)$ for that purchase. The replay checks all 4,160 directed transitions. Each return to a tuple of next doors gives the same pair, and both commands reach all 2,080 tuples. The two intake priorities give the same payer identities. Summing the increments gives the formula by cancellation. The [clearance argument](ADMISSIONS.md#what-the-observer-receives) gives the same endpoint and payment counts for grouped exposure purchases at the same two donors.

From each tuple run the specified probe, checking the return to the same tuple, the two counts and the payer prefix. Seven complete periods of 131 purchases followed by the first 83 reproduce the 1,000 purchases. All 2,080 corrections are different and all 2,080 prefixes are different at each meter. Thus the observer can use a fixed lookup without inspecting a door or attaching dates to receipts. The direct check also compares unmarked recordings with and without the leading probe under both commands and priorities.

## Limits and controls

**The last prefix bit matters for this train.** Buy the two amounts below from launch, all at 3 first, then all at 10, with clearance after each unit. Compare an exposure ending here with one that adds one more at 3. That purchase is silent. The two probe books agree through every receipt and issue up to the indicated prefix's final receipt. That receipt has different payers. This proves sharpness for a fixed prefix of this probe, without claiming a shortest possible input program.

| Meter | Command zero, amounts at (3, 10) | Command one, amounts at (3, 10) | First distinguishing probe receipt |
|---|---:|---:|---:|
| 38 | (0, 21) | (19, 42) | 209 |
| 21 | (19, 1) | (18, 2) | 197 |

**Which boundaries need a reading?** With a known launch the silent purchase proves that zero probes cannot suffice. For an unknown initial clearance, move that silent purchase from the exposure to just before it. Earlier and exposure books still agree separately, and the two final clearances are identical. One can append the same nonempty exposure to both. Any subsequent probes give the same payment words. Thus passive earlier history plus probes confined to the end cannot generally replace information at the first boundary. The two probes above suffice when one can test both boundaries.

**One donor alone cannot give a universal fixed probe.** Each single-donor step permutes the 2,080 tuples. For the donor called $x$ it gives no meter entry at 1,771 tuples and for $y$ at 1,612. For any fixed length $n$, more than half the tuples are silent on the next step and more than half are silent on step $n+1$ of that same donor. Pick a tuple satisfying both. Reach it from launch and compare with the exposure extended by one silent purchase. The next $n$ purchases on the two branches give identical words because the first and last steps of the shifted comparison are silent.

**One pair of response counts cannot suffice either.** At each meter there is a clearance from which 14 successive $x$ purchases are silent. Stop after any number from zero to 14. The whole passive book is the same, so it can select only one common probe. To calculate payment counts, commute that probe before the extra purchases using clearance invariance. The original extra purchases were silent, so differences between the 15 response counts now come only from the shifted extra purchases. From every cleared tuple, 14 successive $x$ purchases give at most four receipts. Thus one fixed probe gives at most five count pairs on these 15 alternatives. The distinction in this experiment comes from their order.

Run **python3 -IBS single.py** in this directory. This is a finite deduction from the payment rule. It gives admitted work in units of the process. A physical energy calibration and a prediction for independent clock or trajectory measurements require further premises.
