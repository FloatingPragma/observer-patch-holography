# Absolute outlet readings from one paid clock

Observer O (32676864) keeps a tally of all payments from R (32674305). Each receipt from the separate pilot K (32676871) closes one reading. Use matched copies of the same caught preparation. Deposit a specified batch on one copy and park it on the other. Include O's tally during loading, the first closing receipt and every warmup inquiry. The clock operator then adds one unit at T before each subsequent pilot receipt. Write Δ(t) for the difference of the two cumulative R tallies at closing receipt t, with t = 0 at the end of loading.

For either mounting, any finite nonnegative worker batch J and every resident opening, the mean of Δ over any whole clock period starting at t ≥ 21 is exactly the weighted sum below. An entry is the numerator of one deposited unit's mean additional science payments to O. N is held outside the working circuit on the line.

| Mounting | Period | T | B | P | Y | R | N |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Line | 144 | 1 | 3 | 8 | 21 | 55 | 0 |
| Branch | 368 | 3 | 9 | 24 | 55 | 141 | 8 |

The ordinary mounted service is the one in [the acquisition](acquire.py). Each working site starts and ends with one resident. It can issue when it holds an excess unit, paying the next of its three cyclic neighbours. Other sites accept payments and stay closed to science. O keeps receipts from R and K distinct. K has no working neighbour. Its single pilot payment to O per closing supplies no feedback to the working circuit. Both arms use the same mounting, initial ready doors and drive. A comparison of different physical cuts needs a matched parked copy at each cut.

## Why a transient opening leaves no offset

Give outlet O value 1 and all other exterior outlets value 0. Let each worker's value h(u) be the mean of the three neighbour values. The entries in the table, divided by the period, satisfy these equations on the actual port lists. They give the unique solution by the maximum principle since every worker can reach an outlet.

1. All finite batches clear. Infinite firing at a worker would pay every neighbour infinitely often. Following a path to an outlet would lose infinitely many units from a finite stock. Terminal losses and final ready doors are independent of the legal firing order. To see this, fix one completed sequence and follow any other legal sequence up to its first attempted excess in the number of issues at some site. That site has already made as many issues as in the completed sequence. Every incoming payer has used at most its completed prefix of doors. The site can therefore hold at most its final resident, contradicting the proposed extra issue. Interchanging the sequences gives equality. Batch addition and the T inquiry commute, including their cumulative payments to O.
2. At each worker fix a hand potential whose increment on a turn toward v is h(u) − h(v). Its three increments sum to zero, so the potential has a well-defined value at each door. Write Φ for their sum over workers. Every issue preserves working stock weighted by h plus Φ plus O's cumulative science receipts. Initial and final resident stocks agree. If F is the effect of one T deposit and A the effect of batch J on stable doors r, the exact identity at every t is

   **Δ(t) = h·J + Φ(Fᵗr) − Φ(FᵗAr).**

3. On these two finite mountings all 243 or 729 openings enter a *single* T cycle by inquiry 21. The cycles contain 144 and 368 distinct states respectively. Over the next full period each copy visits every state on its cycle exactly once. Thus the two sums of Φ cancel, including for initially transient doors. Equivalently, adding any worker batch permutes the cycle by a rotation, since its map commutes with its cyclic successor. The test checks every single-worker map on every opening, including payment counts and its action on the cycle. Composition covers arbitrary finite batches. [Translated complete enumeration](lift.py) · [Earlier cycle test at the original laboratory](../../../../../photon/charged_target/converted_pair/b_probe_read.py)

The initial counter origin matters. If the experiment zeros both counters after inquiry w, the mean of subsequent cumulative differences changes by −Δ(w). On the archived three-wide positive-sense collar, 414 P units give Δ(0) = Δ(21) = 23 on the line and 27 on the branch. Restarting at 21 would give a mean of zero on both instruments. Starting with unmatched stable doors also adds their initial potential difference, Φ(loaded opening) − Φ(parked opening). A measurement that counts only how many payments arrive *during* a full recurrent period has the same sum on both copies.

## What can be identified

With a preparation restricted to p units from P and y from Y, write L and B′ for the two measured means multiplied by 144 and 368 respectively. Matched re-preparations on the two mountings give L = 8p + 21y and B′ = 24p + 55y. Hence y = (3L − B′)/8 and p = (21B′ − 55L)/64. Absolute tallies distinguish every such pair, including large batches with identical recurring phase words. Allowing T and N gives a concrete loss of identifiability. Nineteen P and the equal-budget batch 5 T + 7 Y + 7 N both have (L,B′) = (152,456). A common electrical response of the moving preparation still needs its own calibration.

Run `python3 -IBS lift.py`. It checks the full finite door enumeration against the harmonic equations and checks two complete recurrent windows on 116 matched receiving-book comparisons across the [caught optical preparations](books.json.gz), [batch controls](batches.json.gz) and [equal-budget compositions](counts.json.gz). At each setting it checks the science and pilot totals against the two payers' own issue records, separately for setup and all later inquiries.
