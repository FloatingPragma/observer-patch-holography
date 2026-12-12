# Audit of the first disconnection price

The positive peak survives an independent recomputation **if each copy receives the same exchange word**. Reading the three regional charges and acting on that record gives a cheaper exit in the field ledger. These claims refer to the original 4,1,1 relative weights on the groups at 0, 4 and 9 with probe 37. The [equal-weight comparison](../uniform_release/AUDIT.md) uses different placements and asks about final work.

[Protocol](DESIGN.md) · [Booked circulations](CYCLES.md) · [Primary receipt](readings.json) · [Recalculation](audit.py) · [Exact audit receipt](audit.json)

## Independent check

I reused the Level 1 enrollment reader and the face chart reader, the prescribed signed impulses, the tree and the stated source weights. I reconstructed the fields and prices without importing the producer's release, placement, work, barrier or detector code. The audit uses the programmed increments as inputs. The [separate check of the bookings](cycles.json) supplies their implementation. This is a calculation on a commissioned source with the c3 field clock. Statements about interference additionally use the c4 and c5 calibration and a repeatable coherent apparatus. No booking count is an elapsed time.

Let $R$ be the nine columns of unit paths to 37, $C$ the face boundaries and $K$ all but one column of $C$. Project $R$ onto the cycles by $CX=K(K^\top K)^{-1}K^\top R$, with the last row of $X$ zero. The gradient reader $G=R-CX$ has the required outward sum at each owner. The check verifies $DC=0$, full cycle rank and $C^\top G=0$.

The independent replay carries face coordinates $Y$ and flux $\Phi$ for the transverse electric and magnetic readings $CY$ and $A^{-1}\Phi$. It uses ten columns, one for the opening offset and nine for the marked site charges. At service, the tree transfer adds the columns $(-Xq_0,X)$ to $Y$. The [impulse words](impulses.json) add directly to those coordinates at their scheduled events. Each subsequent field comparison updates

$$
\Phi'=\Phi-C^\top C Y/3,\qquad Y'=Y+A^{-1}\Phi'/3.
$$

For all 162 histories this gives the same rational limits for the residual norm and the same mean above-vacuum work in each class. The audit also runs the two unshaped controls. Leaving out the circulation programme changes the mean one-edge increments to −0.00762512 at the fourth comparison on 3→1, and −0.01207688 at the third on 11→10.

## Why the first price bounds a whole word

For an electric exchange of signed increment $d$ on an edge whose gradient is $g$, the gradient price is $d(2g+d)/18$. In raw units the squared residual norm is

$$
\|U-CB/6\|^2+B^\top(A-C^\top C/36)B,
$$

where $U$ is the residual electric displacement. The audit checks the matrix in parentheses is positive definite. Thus the unmeasured correction to the mean price is bounded by the product of the root mean squares of $d$ and the residual norm, divided by nine. This bound holds at every subsequent registered wait because the field step conserves the quadratic. The estimates include both signs of every correction.

The audit agrees on **all 105 edges**. Ninety neutral or 88 positive edges have zero transfer on every assignment and are outside the nine. In the neutral class the upper probe can move among vacancies there. Its motion keeps the same charge profile. The only further zero is 0–16, a bridge within the first group. Its exchange permutes equally weighted assignments, with the same transverse coordinates. The first costly step after any such prefix therefore has the same price envelope. A batch of disjoint exchanges adds the individual prices because their electric increments have disjoint support. This argument allows arbitrary free field comparisons and quiet services among singles and vacancies.

| Probe class | First separating move | Interval containing the least peak in mean field work |
|---|---|---|
| Neutral core | 3→1 | [0.03253780, 0.03293984] |
| Positive core | 11→10 | [0.01606693, 0.01634742] |

Each move itself disconnects the nine tagged addresses, and the upper endpoint lies below every other positive first-step lower bound. Intervals are rounded outwards. A moved site carries colour with probability 2/3. The price is for separation of tagged addresses averaged over the specified assignments. An individual shot need not move a colour. A material segment with a mixture of histories controlled coherently by a new apparatus requires separate accounting.

## A cheaper use of the observers' own records

On separate feedback trials, take the regional outward sums first. Use the result of **that same trial** to choose the exchange. The unique +2 in the neutral pattern or −1 in the positive pattern locates the minority region, in raw thirds. The measurement is the ideal coarse projection on those divergence sums. This commutes with the field work and the free update. A copy of the answer removes coherence between its distinct outcomes. The price excludes the cost of measurement, the pointer and its reset.

| Core | Minority region | Single exchange | Upper bound on conditional mean increment |
|---|---|---|---:|
| Neutral | 0,3,16 | 3→1 | −0.0140122 |
| Neutral | 4,7,8 | 7→5 | +0.0195394 |
| Neutral | 9,6,11 | 6→20 | +0.0205577 |
| Positive | 0,3,16 | 11→10 | −0.0113516 |
| Positive | 4,7,8 | 3→1 | −0.0215842 |
| Positive | 9,6,11 | 3→1 | −0.0399835 |

Using the exact entries with probabilities 4/6, 1/6 and 1/6 gives an upper bound of **−0.00265864 neutral and −0.01782907 positive** at every wait. In the positive arm, one bit indicating whether the first region is the minority suffices. In the neutral arm two of the three conditional increments have positive upper bounds. The weighted negative mean supplies no per-shot energy guarantee. The probability of moving a colour stays 2/3 in each conditional arm. The [receipt](audit.json) also includes controls conditioned on the weak positions, the full charge assignment, a choice between two exit addresses after resolving the assignment, and a restriction to moving an actual colour. A single inexpensive separately relaxed endpoint is distinct from an exchange route reaching it.

## Reading against the benchmark

The [published tests](https://github.com/openwave-labs/openwave/blob/main/MODELS.md#simplest-test-per-criterion) and [maintainer clarification](https://github.com/openwave-labs/openwave/issues/783#issuecomment-7554634690) allow an effective description derived from readings. The [submission guidelines](../../../../../../docs/OPENWAVE_SUBMISSION_GUIDELINES.md#readings-routes-and-theorem-led-rows) retain the distinction between a process and a supplied premise.

* OW-12 has signed fraction and whole exterior readings in the stated calibrated preparation. The [vacancy test](../../row_12/production_current/README.md) additionally constrains the charge on that inventory. Changing the inventory can select a different value. The [five-setting result](../../row_12/response_selection/README.md) depends on a stronger detector equivalence than facing reciprocity. The measured couplings in this audit enter through the declared electric rule. A requirement selecting the calibrated coupling independently of those readings remains open.
* OW-13 has persistent [three-region signatures](../persistent_comparison/README.md) and a positive deterministic first price on this enrolled sphere. Informed fragmentation and the counterexamples in the field ledger limit any stronger inference from that price. Fixed positions persist even for detached singles. The correspondence to physical light flavours and a breakup threshold covering every proposed daughter channel require further evidence.

The two results support keeping the research claims scoped. Neither constitutes a review of an outgoing package or an official change.

From the repository root with ARCHIVE set to the release's observations directory run

~~~sh
python -B -m model.candidate_laws.reciprocal_seam.openwave.row_13.gradient_release.audit --archive "$ARCHIVE"
~~~

The audit checks the manifest for release 20261203-electric-seams-v1, Level 1 SHA-256 af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3. The sphere, impulse and primary receipt digests are in the audit receipt.
