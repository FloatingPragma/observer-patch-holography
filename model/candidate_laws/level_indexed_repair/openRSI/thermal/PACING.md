# Can the same two clocks time repeated and uninterrupted purchases?

**2a and 2b · OW-26 and OW-27 · bounded Level 202 opening 1486.** Observers 19 and 40 cannot distinguish 26 cleared purchases from one by their own payment books and carried clock marks, even after all 156 receipts. Observer 8 can distinguish them at **entry 35**. A proposed stationary rate contrast would require the same phase of a repeating six-receipt pattern at 19 to take over ten times as long on average in one part of the run as in another.

A second test increases the uninterrupted purchase size. The same contrast at this budget conflicts with a repeatable duration at 19 for ordinary balanced purchases. Three such purchases suffice.

[Native records](pacing.json.gz) · [Acquisition](acquire_pacing.py) · [Independent reader](pacing.py) · [Earlier exposures](shells/FRONTS.md) · [Enclosure proof](PAST_93.md)

## Matched histories

Use command zero, zero shift and route, thresholds 113 and 118. Start after first clearance. Grant the two amounts jointly to 3 and 10 respectively. Clear between repeats. Use both priorities separately. Both worker traversals agreed. The two starting credits at 19 and 40 are 121 and 122. Compare every signed entry at each endpoint and the raw latest opposite mark at **every** receipt, without resets. Number receipts and entries from one after the initial cut.

| Purchases | Repeats | Receipts at 19 | At 40 | Source |
|---|---:|---:|---:|---|
| 20 and 20 | 26 | 156 | 156 | New |
| 520 and 520 | 3 | 468 | 468 | Earlier |
| 312 and 728 | 1 | 132 | 180 | Earlier |
| 728 and 312 | 1 | 180 | 132 | Earlier |
| 1,872 and 4,368 | 1 | 792 | 1,080 | New |
| 4,368 and 1,872 | 1 | 1,080 | 792 | New |

* The first row and the first purchase in the second agree on all 312 entries and 156 marks at each endpoint. The first changed entry is 35 at 8 and 33 at 23. All eight individual payment words repeat exactly in each of the 26 short blocks.
* Both smaller unbalanced purchases have the same endpoint histories as the short repeats through at least receipt 95. The two larger ones match all three earlier balanced purchases through **468 receipts**, including each subsequent issue, at both endpoints.
* The reader reconstructs every payment word and then the marks by matching transfers across the whole concatenation. The native acquisition checks both service orders against the same opening. These are deterministic comparisons selected with the earlier service replica.

The [single-menu decoder](shells/CUTS.md) uses different information. Comparing with a relay can supply boundaries invisible to the endpoints.

## The rate test

Let $R_H,R_L$ be constant rates of 19 relative to 40 in the unbalanced trials with more and fewer receipts at 19 respectively, at one budget. Allow unrelated phases and arbitrary positive transit times. Put $q=R_H/R_L$. [Square-root pricing](shells/README.md#a-test-of-the-clocks) with fixed relative gains on each pair would give $q=15/11$, even if the gains change with budget.

Assume that identical prefixes of local payments and carried marks from the same clock preparation give the same elapsed readings at that endpoint. The rule may use unbounded memory and nonuniform gaps. Access to other information such as a separate timing mark, the grants or a later report by 8 can invalidate transfer.

Start with an interval of 19. On H take the first receipt of 40 that knows its beginning and the last receipt of 40 known at its end. Do the reverse on L, now using that same interval of 40. The outer duration exceeds $R_H$ times the intermediate one, which itself exceeds the inner duration divided by $R_L$. Every pair of [enclosures](PAST_93.md#an-interval-test-with-no-assumed-dates-for-the-receipts) therefore costs a factor greater than q. Every step stays within the compared prefixes.

**First test, original budget.** On the run of 26 purchases time fifteen intervals at 19 from receipt $2+6j$ to $8+6j$ for $0\le j<15$. Each runs from the second receipt of a block to the second of the next. Write I for the sum of the central three and O for the other twelve. Twelve pairs of enclosures take receipts 2–92 to 38–56. Consequently

```math
(O+I)/I>q^{12},\qquad
 \frac{O/12}{I/3}>\frac{q^{12}-1}{4}>10.08\quad(q=15/11).
```

A repeatable period at this phase would give one. No clearance needs a timestamp. Only the original 1,040-unit trials use the assumed rate contrast.

**Second test, enlarged budget.** On three ordinary balanced purchases time T from receipt 1 to 468 and d from 156 to 312 at 19. The two larger unbalanced histories give **51 pairs** of enclosures from 1–468 to 155–314. The last interval contains d. Hence

```math
T/d>q^{51}>7{,}406{,}742\quad(q=15/11).
```

If the intervals between last receipts of consecutive purchases repeat, and the time from receipt 1 to 156 costs at most one such interval, then $T/d\le3$. Those readings require $q<3^{1/51}<1.0218$. This excludes the extrapolated contrast under those conditions. The original smaller pair remains a separate test.

**Precision and control.** If durations on identical local prefixes can differ by a factor up to c in either direction, replace the k-pair factor by $q_{\min}^k/c^{2k+1}$. There are $2k-1$ internal transfers and one at each end. Use rate bounds valid on the actual intervals. Alternatively, assign each receipt its index plus the latest opposite count measured from the start and floored at zero. This preserves every causal comparison in the two books. All fifteen periods are 12 and $T/d=933/312$ in this equal-rate account. The records admit a choice of elapsed time.

## Two microscopic tests in the second interval

On the three balanced purchases match transfers between 19 and 8 within d. At 8 the enclosed receipts run from 474 (473 under reversed priority) to 934. The last receipts before runs of issues give **333 cuts** from entry 946 to 1,866, all within the second purchase. The question “were the last two entries both receipts?” changes answer **204 times** on these cuts. The tests have different physical premises.

* **Memory and release.** On the [fixed autonomous detector hypothesis](RELEASE_19.md) with certain answers on undisturbed copies, the excitation action in units of $\hbar$ on d is at least $204\pi/2$. Use the [local release inequality](PAST_93.md#a-local-release-with-the-same-39-readings) on the balanced run, with $M=q^{51}$ and $\alpha=204\pi/2$. At the proposed contrast $204M>1.51\times10^9$. This is the coefficient in a bound on action divided by duration in units of T. It counts no additional changes. Physical readout, coverage on d, pressure, geometry, G and radial equations remain hypotheses. Driven alternatives need a drive comparison on each change interval.
* **Thermal calibration.** Suppose a separate instrument registers the [normalized Gibbs autocorrelation](CROSSOVER.md#test-a-proposed-clock-on-the-same-readings) at 177 distinct dates among those cuts, with visibility at least $1/2$. Use the same physical ordering and conversion to 19's units. If $2\pi\beta\hbar/T\ge4\times10^{-6}$, the proposed compression puts $2\pi\beta\hbar/d>28$. Exact zero off-diagonal correlations would then require at least **178 levels** by the [finite thermal result](CROSSOVER.md#when-the-extra-level-is-compulsory). The bit changes alone establish neither these correlations nor the temperature or instrument.

Run `python3 -IBS pacing.py` in this directory. Run `python -B acquire_pacing.py` in the repository environment for a fresh native comparison.
