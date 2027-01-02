# What does the detector predict when the same pair returns?

**2a and 2b · OW-26 and OW-27 · bounded Level 202 opening 1486.** Ask 23 only at the ends of [completed local updates](COMMITTED.md). A detector at the minimum cost for its first ten signed pairs in the original purchase predicts **at least three steps** for the next wait. This applies even though 23 receives just one payment from 38, the same as on an earlier one-step wait. Adding a bit that 23 can read from its own history changes the test. Now the minimum is impossible at any later date.

[Archive and questions](COMMITTED.md) · [Sharp ten-reading theorem](../../phase_marks/TEN.md) · [Exact replay](revisit.py) · [Common step across preparations](SHARING.md)

## What to measure

Use command one at clearance with shift and route zero, thresholds 113 and 118. Give 21 and 38 either 40 or 60 units each. Keep each priority and each [additional grant at 40](EXTERNAL.md) separate. At 23 number the nonempty groups of signed entries from one after clearance. Each maximal run of a sign is one such group. A stop follows the completed update. Read the previous and current signed postings, including their signs. In the second experiment also ask for the parity of receipts from 40 since clearance.

| Question | Preparations with ten different answers at ends 23 through 32 |
|---|---|
| Signed pair | Original O and Late L |
| Signed pair and parity | All four, including Early E and Middle M |

The questions use different instruments. Both are passive, with no date, stop number or outside information given to the detector. Use the [same autonomous evolution on separately stopped copies](../../phase_marks/EIGHT.md#assumptions-and-sharp-constants), including any grant choices, timing, power and memory in the energy accounting. The books establish the answers and the order. A physical way to sample the ends without changing the preceding evolution remains a premise. No stops inside an update are required.

Let $T$ run from end 23 through end 32, and $\Delta=T/9$, on a named observer's calibrated clock. For either row the [ten distinct readings](../../phase_marks/TEN.md) imply

```math
 \frac{ET}{\pi\hbar}\ge8.1,\qquad
 \frac{ET}{\pi\hbar}\le8.101\ \Longrightarrow\ \text{all nine waits equal }\Delta .
```

Here $E$ is the whole instrument's mean excitation in conjugate units. The second implication requires certainty even for arbitrarily close unequal waits.

## Signed pair alone

At equality the cyclic span in a purification is ten dimensional, with uniform spectral weights at excitation energies $2\pi\hbar j/(10\Delta)$, $0\le j<10$. The first ten translates are an orthonormal basis. Each occurs with a different certain label. On this span the detector effect for each label must be its basis projection. A later certain answer is therefore a return to the same ray. Comparing levels zero and one shows that the date difference from the matching sample is an integer multiple of $10\Delta$. A label absent from the first ten is impossible.

In O and L the labels from 23 through 32 are **ABCDEFGHIJ** in the [local alphabet](COMMITTED.md). Both then give **CDEFGH**. End 39 gives E in O and I in L. The following are the least waits in units of $\Delta$, with any additional full ten-step cycles allowed separately.

| Interval on 23's book | O | L |
|---|---:|---:|
| 32 to 33 | 3 | 3 |
| Each from 33 to 38 | 1 | 1 |
| 38 to 39 | 7 | 1 |
| Total from 23 to 39 | 24 | 18 |

At fixed priority the signed past through end 38 agrees across O and L. **Withhold the dates and pair at end 39.** Under this minimum calibration the waits in the last single interval must differ modulo ten in each preparation's own step units. Without a bound on additional cycles this gives no ordering of their durations. The ten-level clock realizes all these answer schedules. It does not generate the payments.

A smaller comparison already separates a clock rule. The updates ending at 25 and 33 both add just one receipt from 38 after an issue to 40. Both give C. A fixed elapsed increment for this local pattern would give the same wait both times. If the cost were at most 8.101, the first ten would have equal gaps and this rule would place 33 one step later. Ends 23 and 33 have different answers, supplying the tenth zero in addition to the first nine. The [finite clock inequality](../../phase_marks/PERIOD.md#a-finite-word-fixes-three-minima) then requires $ET/(\pi\hbar)\ge90/11>8.101$. Thus that local rule excludes the whole low-cost interval. It remains possible at higher cost.

In E and M the first **eight** answers differ. At the corresponding eight-stop minimum the same span argument excludes a new label at any date. The first absent label appears at 35 in E, 37 in ordinary M and 38 in reversed M.

## Signed pair with one extra bit

In all preparations end 25 gives C with two receipts from 40 on record, while end 33 gives C with three. This eleventh answer is absent from the first ten, so the span argument excludes equality even for an unlimited wait.

**How much more energy does a deadline require?** Use any upper bound $U\ge T$ on the duration from end 23 to 33. Then

```math
 \frac{ET}{\pi\hbar}\ge8.1+
 \min\left(0.001,\frac{24}{891\pi^2}\frac{T^2}{U^2}\right).
```

In particular if $U\le1.5T$ the cost is strictly above 8.101. This holds with the ten dates initially arbitrary.

Only costs at most 8.101 need proof. The dates up to 32 are then regular. Write $X=(H-E_0 I)\Delta/\hbar$, $M=U/\Delta\ge9$ and let $d(X)$ measure distance to the ten nodes $2\pi j/10$, capped at $\pi/10$. By the [clock remainder bound](NOISY_PAIRS.md#a-lower-bound-on-the-clock-remainder) and the first nine zero moments,

```math
 E\Delta/\hbar-9\pi/10\ge 2\langle d(X)^2\rangle/(3\pi).
```

Recenter the eleven translates at the middle of the allowed interval by a common unitary. Round $X$ to its nearest node. The eleven rounded vectors span at most ten dimensions. Since the eleven originals are orthonormal, the sum of squared changes is at least one by projection onto the rounded span. For a centered date of absolute value at most $M/2$ in steps, each spectral phase changes by at most $K d(X)$ for $K=\max(M/2,20/\pi)$. Use the bound 2 in the capped region. Hence $11K^2\langle d(X)^2\rangle\ge1$. The resulting excess is at least $6/(11\pi^2 K^2)$. The cap contributes $6/4400>0.001$ and the other branch gives the stated expression. At $U/T\le1.5$ both exceed 0.001.

## Two other observers can supply the deadline

Use the [signed comparisons](EIGHT_DATES.md#two-enclosures) with fixed consistent affine conversions. The following intervals bracket end 23 at posting 31 through end 32 at posting 44, or through end 33 at posting 45. Each interval is timed by one observer.

| Observer | Start receipt | Through end 32 | Through end 33 |
|---|---:|---:|---:|
| 19 | 2 | 10 | 10 |
| 40 | 4 | 8 | 9 |

The start marks reach 23 no later than posting 22. Receipt 10 at 19 sees at least 54. At 40 receipts 8 and 9 see postings 44 and 51 respectively. This works in all 24 trials. The payments through the comparison are unchanged by raising either donor grant above 40, since both pay three throughout the first 44 half-services with peak expenditures 34 and 36. The comparison uses order within the signed books to match payments, with no need to time individual postings within an update.

Take the smaller duration in each column after conversion to 19's units, calling them $V$ and $U$ respectively. In the parity test, even without an elapsed reading at 23 one may use

```math
 \frac{E}{\pi\hbar}\ge J=
 \frac{8.1+\min(0.001,24V^2/(891\pi^2 U^2))}{V}.
```

Indeed the lower bound as a function of $T$ after dividing by $T$ is decreasing on $0<T\le U$. Each branch has negative derivative there, and $T<V$. In O the [same two-release comparison](EIGHT_DATES.md#a-held-out-gravity-comparison) can use this $J$ for the covered parity instrument. This version omits intra-update samples and receipt spacing assumptions. It retains the static geometry, measured survey, calibrated clocks, source coverage and detector hypotheses. In E, M and L the additional grant and its controller need independent accounting on the changed preparation. No mass or elapsed time has been read from a count.

Run `python3 -IBS committed.py` and `python3 -IBS revisit.py` here, then `python3 -IBS ../../phase_marks/ten.py` for the arbitrary-date certificate.
