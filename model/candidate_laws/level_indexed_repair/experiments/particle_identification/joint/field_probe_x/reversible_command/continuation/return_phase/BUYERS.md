# Which signs survive a buyer paying back?

**Observer N can read opposite signs at the two exits of the same fork. The incoming deposit reads zero on both preparations.** The signs survive when the observer that sent the deposit can also send payments back during the inquiry. The guide accounts for the difference. This is a way to resolve a signed response and also a control against assigning that sign to the travelling unit alone.

[Predictions](RETURN_PLAN.md) · [Input and return controls](buyers.json.gz) · [Sign standards](signs.json.gz) · [Original flight inquiries](cuts.json.gz) · [Independent reader](buyers.py)

## 2a · One reading on an unaltered flight

On two bounded Level 202 mountings of the [1940 flight](../README.md), W = 32670721 receives from B = 32670726. W pays N = 33358336. N sends to P = 33363969 or Z = 33358343 according to its setting before launch. At each cut let the payment reach an exterior buyer. On a matched copy take the surplus into custody at that cut. Keep the actual doors and deposits. Only after this comparison supply 24 single grants at W, clearing each before the next. Other buyers remain passive. During this inquiry run once with B passive and once allowing B to spend its surplus too.

N reads only its **first 13 new entries**, ending on its seventh new receipt. Each pair of columns below also holds with B enabled. Even the 13 entries themselves agree between those settings for each arm.

| Prepared route | Custody cut | Intact | Custody | Intact minus custody, modulo three |
|---|---|---:|---:|---:|
| W → N → P | W | 0 | 0 | 0 |
| W → N → P | N | 0 | 0 | 0 |
| W → N → P | P | 0 | 1 | −1 |
| W → N → Z | W | 1 | 1 | 0 |
| W → N → Z | Z | 1 | 0 | +1 |

The two exit readings come from separate trials. They do not count a pair created together. On the first route the −1 in the P pocket and the +1 left behind sum to zero. On the second route the +1 in the Z pocket and zero left behind sum to the initial 1. The initial 1 is already present with W removed. In the [commissioned detector](../SECTORS.md), fresh admissions at W, P and Z in place of the flight give 0, −1 and +1 against the blank in both settings. No inference to electric charge or a particle species follows from these signs.

### How N obtains the sign

The first new receipt is from W. N then makes six payments, two to each neighbour. After each payment to P, N records a bit for whether the next receipt is from P. Otherwise it comes from W. Repeat for Z. Each leaf cycles through N, first buyer, second buyer. The two bits 10, 00 and 01 therefore identify its initial offset 0, 1 or 2 from facing N. Allowing B to pay can change how many grants elapse before W pays again. It cannot replace either P or Z in N's book.

With offsets $p,z$, the reading is $z-p$ plus one if N first paid Z, reduced modulo three. This is the [earlier](../SECTORS.md) $\alpha-\beta$ because the stock weights at N,W,P,Z are $0,0,-1,1$ and the ready door increments are payer weight minus recipient weight. Finite enumeration gives the same 27 local words and readings across all 81 four-worker and 243 five-worker openings. The native records above check the standards and original flight cuts separately.

## 1 and 2b · What the boundary changes

Require the same additive stock weights before and after enabling B, with a potential for each door and zero weight beyond the respective active sets. Previously $3W=N$. With B active, $3W=N+B$ and $3B=W$. Thus $B=W=N=0$, leaving $P=-Z$ and $3Z=0$. Normalizing Z to one modulo three selects exactly the sign read above. Enabling a P buyer instead forces P to be zero. **The only common assignment across these two extensions and the original cut is zero.** This result allows any abelian target group. It leaves open readings that include the boundary current.

The [earlier Z-only calibration](TRANSFER.md) selected a different sign by requiring subdivision into ninths on the original apparatus. A direct period test locates the discrepancy. On the commissioned start repeat W grants, now allowing B to pay throughout. Each full turn pays each neighbour once. If all five doors return, the full turns $n,w,p,z,b$ satisfy
$$
3b=w,\quad 3p=3z=n,\quad 3n=w+p+z,\quad 3w=n+b+g
$$
for $g$ W grants. Hence $(n,w,p,z,b)=(9,21,3,3,7)g/47$. Integrality requires a multiple of 47. The measured first return is 47. The passive control first returns at 18. These are counts of supplied grants on this opening.

**N sees exactly the same 54 entries for 47 W grants with returns as for 54 W grants without them.** W records seven extra receipts from B. The two uninvolved leaves also have identical words across the comparison. Repeating with P and buyer 33360896 or Z and buyer 33358338 gives the same period and seven returns on both mountings.

On copies stopped after 0, 18 and 47 grants, freeze the buyers and use the original Z inquiry. With B enabled during the W series the three readings are 0, 3, 0 modulo 18, against 0, 0, 17 with B passive. The measured return counts are 0, 3, 7. Subtract 13 per return and the W readings agree, including $0-7\cdot13=17\bmod18$. The same correction works for the other two series with their old gains, 13 for P and 1 for Z. This requires the local receipts at the boundary. N alone cannot recover that correction from its identical books.

Run `python3 -IBS buyers.py` for all checks. With the native dependencies replay [the input controls](buyer_run.py) and [the original flight cuts](buyer_cuts.py) with `python3 -IB buyer_run.py` and `python3 -IB buyer_cuts.py`.
