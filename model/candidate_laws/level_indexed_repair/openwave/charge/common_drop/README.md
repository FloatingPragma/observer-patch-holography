# When do two receivers have the same electric gain?

**2a and 2b · OW-01.** On the Level 202 pickup, observer 32676891 receives six payments when B is funded. Observer 32674315 receives six when A is funded. Equal counts alone allow one buyer to value each receipt twice as highly as the other. A separate fifteen-grant comparison tests that ambiguity. **If the electric comparison below holds, a reference charge at A predicts the same signed charge at B.** The shorter test needs just the N–B bond and a reference at N.

## What the observers record

Use the thirteen workers of the [resting capture pickup](../../../experiments/particle_identification/energy/rest_pair/outlet_calibration/README.md). Warm the filled workers with three grants each. Start each comparison on a copy after clearance. Each buyer counts its own incoming tickets from that cut to the next clearance. The three selected buyers each have just one paying neighbour. All three funding trials admit 4,032 grants and restore the opening doors and single residents.

| Funded worker | Buyer of A, 32676891 | Buyer of N, 32674332 | Buyer of B, 32674315 |
|---|---:|---:|---:|
| A, 32676894 | 1,548 | 18 | 6 |
| N, 32674335 | 18 | 1,773 | 591 |
| B, 32674330 | 6 | 591 | 1,541 |

In the [distributed control](../../../experiments/particle_identification/energy/rest_pair/outlet_calibration/reciprocal_bonds/README.md), admit one grant per exterior door at its payer, fifteen grants in all. Each worker pays once through every door. Every internal bond has zero net transfers, and each selected buyer receives one payment. Placing all fifteen at B gives the three buyers 0, 3 and 6, four net transfers from B to N and changed doors.

Multiply the distributed load by $k$. The recorded complete turn can run $k$ times because it restores every working door and resident. The unused extra funding only increases the available balances during earlier turns. No legal order can first exceed this schedule at a worker. At that point all other workers have issued at most their scheduled counts, so the worker has received at most its scheduled receipts and has at most its final one resident. Exchanging the two completed schedules gives equality. Thus each buyer gets exactly $k$ copies of its own ticket, with every internal net zero. This is a deduction from the measured cycle. The [reader](check.py) compares the resulting words byte for byte with the actual opposite-source purchases at $k=6$ for A and B, and $k=591$ for [N and B](../../../experiments/particle_identification/energy/rest_pair/outlet_calibration/ADJACENT_PLAN.md).

## The electric test and its precision

Let X be A or N. Measure potentials relative to one common reference, subtracting the blank. Write $V_X(B)$ for the potential at X when B is funded. Three physical premises suffice.

1. At each end, the buyer's identical local word on the control and the opposite drive gives the same potential reading at its paying neighbour. The buyers can use different nonlinear calibrations.
2. On the distributed control, zero net transfers imply zero potential difference on each bond along the path from X to B. From A this path runs through 32676893, 32676868, 32674307, 32674328 and N. From N it takes one step.
3. The two equal doses couple reciprocally, so $V_X(B)=Gq_B$ and $V_B(X)=Gq_X$ with one nonzero transfer coefficient $G$ for that pair. Here $q$ is the source response per grant. The common dose is included in $G$.

The first two comparisons give $V_X(B)=V_B(X)$ through the distributed control. Reciprocity gives $q_B=q_X$. No detector gains need be fitted. With exact reciprocity, let $E$ sum bounds on the two changes of reading at matched words, any reference mismatch, and the absolute potential differences along the control path. The triangle inequality gives

$$
\left|q_B/q_X-1\right|\le E/|V_B(X)|.
$$

A lower bound on the nonzero denominator greater than $2E$ excludes a half.

**Why the zero-current test matters.** Write $H_{ij}$ for the complete turns at $i$ when $j$ is funded. Its three measured columns give symmetric entries on A, N and B. Set $d_B=1$ and all other $d_i=1/2$. Value turns at $i$ by $d_i$ each. The symmetric response $G_{ij}=2d_iH_{ij}d_j$ with $q_j=1/(2d_j)$ gives exactly $d_iH_{ij}$ on these three sources. Every receipt stays unchanged. This account gives B half a unit. On the control its only step along either path is $k/2$ across N–B despite zero net transfers. It attains the bound. An independent potential comparison across that bond on the distributed control can distinguish this account from common unit gain.

## What carries over to a real flight?

On the original A or B single catch, the opposite buyer gets **zero** raw payments. The [door correction](../../../experiments/particle_identification/energy/rest_pair/outlet_calibration/README.md#how-the-observers-read-a-single-redemption) supplies the entire crossed work reading of $6/4032=1/672$ in both directions. For a buyer with sole payer $i$, the turns under funding at $i$, divided by 4,032, give the harmonic calibration for that buyer. The verifier checks the balance at each worker and the change between the two paid door surveys.

The books establish the payment comparisons. Electric voltage, reciprocity per charge, an electron reference and transfer from a local grant to the actual caught product still need independent evidence. The [integer-charge question](../../ChargeSpectrum.lean) also asks which independently isolatable products the argument covers. OW-01 stays Conditional.

Run `python3 -IBS check.py` here for both priorities and both service orders on the archived panels.
