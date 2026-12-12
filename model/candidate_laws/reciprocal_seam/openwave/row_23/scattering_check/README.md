# What survives a change of the comparison at contact?

The ring observers keep both the final distance and which colour arrived on which side. On the ten-owner ring, at a fixed stopping setting, the exchange coefficient they infer changes with spatial resolution. A control where the two colours bounce off one another reproduces **every order-blind reading**. The order-sensitive comparison separates them. Two isolated tags driven by identical random commands, one tag per copy of the same ring, reproduce **every sharp position history**. This limits the inference from the position records.

[Design](DESIGN.md) · [Source instrument](../colour_scattering/README.md) · [Independent recomputation](audit.py) · [Results](audit.json) · [Finite comparison](Cutoff.lean)

## How to test a change of scale

Observer 1557806850 and nine neighbours compare the displacement of green from red in cyclic order. Form nine bins numbered 1 through 9, with the two neighbours at 1 and 9. Let $K$ be the one-attempt transition matrix. At each appointment the experiment ends with probability 1/11, otherwise it makes a random exchange attempt. The detector probabilities are the entries of $G=(11I-10K)^{-1}$. For the periodic two-copy walk that can reach coincidence, keep all ten bins during propagation and drop bin 0 only at the readout. Its missing probability is a known coincidence outcome.

The audit constructs the nine-bin matrix from address permutations on coloured words, then checks it against the Collider counts for the [booked experiment](../colour_scattering/readings.json). It enumerates each bond, both decisions and all launch addresses. The independent propagation uses 401 terms of the probability series. The omitted row mass is at most $(10/11)^{401}<3×10^{-17}$. The script imports no producer functions.

Project the stopped tables onto the first $n$ standing waves $√{2/10} sin(πkr/10)$ ordered by the isolated motion. Compare the inverse tables **after projection**, so a trip through an unresolved mode and back contributes to the inferred interaction. Use the normalized sum and difference of the two endpoints, denoted by + and −. In each parity subtract the inverse of the projected observed table from the inverse of the projected reference. Divide by the outer product of the projected endpoint vector, checking the entire matrix against the resulting coefficient. Twice the off-diagonal exchange is the plus coefficient minus the minus coefficient. These are dimensionless quantities in the calibrated one-tag exchange units.

| Reference at coincidence | Two modes | Four | Six | Eight | All nine |
| --- | ---: | ---: | ---: | ---: | ---: |
| Stop at first coincidence | 1.532151 | 1.256004 | 1.075836 | 1.007853 | 1 |
| Permit a return from coincidence | 0.664605 | 0.484504 | 0.376296 | 0.337705 | 1/3 |
| Reflect | 1.392405 | 1.149327 | 1.030849 | 1 | 1 |
| Two copies with identical commands | 0 | 0 | 0 | 0 | 0 |

The last row uses the same permutation of addresses on both copies at each attempt. An induction starting from distinct colours gives both measured positions after every command. No number of sharp address readings can separate that account from the common ring. The [phase comparison](../colour_scattering/ORDER.md) tests an extra operation. Its scope depends on the coherent apparatus.

## Why the first three differences cannot vanish

The reference stopped at coincidence has inverse with diagonal 3 and nearest neighbours −1 on the path. Its eigenvalues are $3-2 cos(kπ/10)$. The observed inverse subtracts 1 on the plus endpoint and zero on the minus endpoint. A symmetric local comparison subtracts $s$ and $t$ respectively. A hold of strength $a$ and a direct reversal of strength $b$ give $s=a+b$ and $t=a-b$, with $a,b≥0$, $a+b≤1$. Reflection gives $(1,1)$. For the walk through coincidence, eliminate the zero bin with diagonal 3 and two entries −1. This subtracts $2/3$ on the plus endpoint and zero on the minus endpoint. That reduction uses this stopping setting.

For an endpoint with coefficient $w$, let $h$ be the sum of squared endpoint overlaps divided by the respective inverse eigenvalues on the omitted modes. Each squared overlap is $0.4 sin^2(kπ/10)$ on its parity. Solving the omitted equations gives an extra return $wh$ times the total endpoint amplitude. Eliminating that amplitude therefore replaces $w$ by $F(w,h)=w/(1-wh)$. Each return is below 1 by normalization and the strict eigenvalue bound. Each is positive when a mode of that parity is omitted.

Write $h,j$ for the plus and minus returns. The reported contrast is $F(1,h)-F(s,h)+F(t,j)$. The first difference is $(1-s)/[(1-h)(1-sh)]$, and $F(t,j)-t=t^2j/(1-tj)$. Both contributions to the change from full resolution are nonnegative. If both parities omit a mode, equality needs $s=1,t=0$. [Lean](Cutoff.lean) checks strictness under these bounds. At eight modes only a plus mode is missing, so reflection can tie its full-resolution reading. The audit checks this endpoint and includes a half-reflecting control.

This result concerns the spatial response of the specified exchange process. The two-copy control shows why a claim about an intrinsic colour interaction needs an independent choice of reference and a detector that can see more than sharp positions. The test supplies neither an absolute momentum scale nor a field-theory running coupling.

From the repository root run

```sh
python -B model/candidate_laws/reciprocal_seam/openwave/row_23/scattering_check/audit.py
(cd Lean && lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam/openwave/row_23/scattering_check/Cutoff.lean)
```
