# Seven neighbouring faces respond during the signed-current experiment

**The central face reading changes by −4 while two neighbouring readings undergo positive changes as large as +2. All seven contrasts return to zero before the last science contacts.** These are paid measurements during the same [two groups of four releases](../README.md) whose signed currents differ by one unit around the ring. Opening the apparatus after capture produces a second face response on an exterior observer’s own clock. The paid closing stocks and ready doors account for that response.

### A face reading taken independently of the science tickets (2a, 2b)

Use the [existing face and seam instruments](../../../../../field_release/README.md). For each cut, buy the next job at each of the 24 boundary stations on independent copies. Its actual paid door gives the local term of each oriented face reading $B$. If $r$ is the ready side and $k_+,k_-$ point along and against the face boundary, the term is $[k_-<r]-[k_+<r]$. The central face follows increasing ring order. Each of the six neighbouring faces traverses its shared bond in the opposite direction. All 24 stations are physical working observers. On 11 of 5,952 challenges the chosen door leads to a physical collector, with the side recorded by the payer. A working payee confirms every other assay.

Keep the eight original source admissions, guided permissions, and terminal captures. Define interval $n$ from motor receipt $n$ to receipt $n+1$ at observer 32670726. Science has its appointment before the next full motor turn. The separate seam reading $e_i[n]$ counts net ordinary transfers on bond $i\to i+1$ during that interval. The signed current $j_i[n]$ weights each payment by its **recipient's** previously calibrated stock coefficient. Its integer representative for each payment is fixed at −1, 0 or +1. Conservation of the measured charge is modulo three. A physical electric field proportional to $e/h$, a real electric current proportional to $j/h$, and a common elapsed interval $h>0$ are hypotheses to test.

The table shows group A minus group B, using each face's change from its own opening. The neighbouring face labelled $i$ shares bond $i\to i+1$. Both ends record all transfers, including exits to the six catchers and all clock payments. Independently summing the net transfers around each face gives the negative of its paid change on every exposure and interval.

| Immediately after interval | Center | Neighbours 0, 1, 2, 3, 4, 5 |
| --- | ---: | --- |
| 6 | −1 | 0, 0, 0, 0, 0, +1 |
| 10 | −4 | +2, +1, 0, 0, 0, +1 |
| 11 | −3 | 0, +2, +1, 0, 0, 0 |
| 12, immediately before capture | 0 | 0, 0, 0, 0, 0, 0 |
| After all captures | 0 | 0, 0, 0, 0, 0, 0 |

### An Ampère prediction tested on the same intervals

On each seam, consider the [clock-stepped Ampère update](../../../../../../../../../../../Lean/Screen/ScaledMaxwellStability.lean#L271) under the proposed physical readings. With constants absorbing units and clock scale, it requires
$$
k_i\big(e_i[n+1]-e_i[n]\big)=a_i B_{\rm center}[n+1]-b_i B_{{\rm neighbour}\ i}[n+1]-g_i j_i[n].
$$
Here $B[n+1]$ is read **after** interval $n$. The two face coefficients allow unequal positive weights on the two adjacent faces. The early common quiet intervals remove any constant opening offset in this group comparison.

On bond **4 → 5**, interval 6 gives an electric-count change of **+1** into the next interval, central face contrast **−1**, neighbouring contrast **zero**, and **no science transfer in either direction** during interval 6 on that bond. This requires $k_4=-a_4$. No choice of positive weights for the electric reading and central face satisfies it, even allowing an arbitrary current scale. The zero current on this seam and interval follows from the missing transfers and is independent of how nonzero ternary charges are lifted. Simultaneously reversing seam orientation reverses both sides of the comparison.

For the fixed integer representatives, four time rows on each of seams 0, 1, 4 and 5 give determinants **1, 1, 2 and −1**, respectively, for the four columns of electric change, central face, negative adjacent face and negative signed current. Each such seam would require all four constant coefficients to vanish even if signs are unrestricted. Under equal face weights the time-summed central-minus-adjacent contrasts are **−17, −17, −15, −15, −17, −17** while every signed bond-current integral is +1 and the starting and ending seam signals are zero.

These tests concern the named readouts and the fixed indexing on this supplied clock. A field defined on other measured quantities, a time-dependent response, a different relation between current and the ternary readings, or a spatial calibration mixing further faces would have to supply its own prediction. The finite Faraday balance alone does not identify this excitation as electromagnetic radiation.

### What happens after the launches are absorbed?

After all sixteen original clock payments at the catcher and all eight science captures, open **every** station to ordinary free service. Add no grants. The stored science and motor payments can now travel. Observer **32670725**, outside the science ring, receives two new payments on distinct service visits. Take face readings at each of its two credits and again at complete clearance. The table shows A minus B changes from reopening. Together the eight actual continuations record 74, 140 and 4,053 payments during the three successive intervals.

| Material at reopening | First new credit | Second new credit, center and neighbours | At clearance, center and neighbours |
| --- | --- | --- | --- |
| Actual captured stock and doors | All zero | −4, 0, 0, 0, 0, +2, +2 | −9, +4, 0, +1, −2, +3, +2 |
| Fresh stocks and doors reconstructed from the paid closing books | All zero | Same | Same |
| Same captured stocks, all six ring doors facing outwards | All zero | All zero | All zero |
| Motor executed, science source withheld on the original openings | All zero | 0, −2, −1, 0, 0, +1, +2 | +1, +5, −1, 0, +2, −2, −5 |

The fresh reconstruction predicts **every new bilateral word** on the actual continuations. The common-door control preserves the full catcher holdings and gives identical future records for matching terminal placements. The dark control shows what the stored clock payments and original doors can do on their own. The later face change is a real detector response. On these exposures it can be recreated using the measured detector and guide configuration.

Run `python3 -IBS read.py` for the independent [receipt replay](books.json.gz). In the law's NumPy environment `python3 -IB acquire.py` reacquires all cuts on physical collar widths 8 and 10.
