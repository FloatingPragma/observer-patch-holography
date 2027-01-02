# What does B learn when two neighbours compare their books?

**2a and 2b · OPH-15 and OW-26.** On each of twelve openings U and W can predict how uncertain B’s last payment should be if all its available choices are equally likely. A three-reader count detects departures from this prediction even when all pair tables, total work and the reconstructed work geometry agree.

## A bound from three contacts

Use the [four-reader path](../README.md) U–B–W–D. Register each reader’s last numbered issue before A hears from P. A is U or W. Let $N$ be the ordered pair of U’s and W’s last doors. Mark each of the three contacts UB, B’s exit and BW when either endpoint last paid across it. The exit only takes payments. Write $C$ for the number marked. No two neighbours last paid one another in both directions on these records.

B marks one contact. Each neighbour pointing to B marks a different one and rules out its own door for B. Thus $C$ is known from $N$ and the list available to B has $4-C$ choices. Let $Q$ be the sum of the three pair frequencies of marked contacts and $V$ the frequency of marking all three. For **any distribution** on these records,

$$H(B\mid N)+\ln(3/2)\,Q\ \le\ \ln3+\ln(9/8)\,V.$$

Indeed $(4-C)(3/2)^{\binom C2}=3(9/8)^{[C=3]}$ for $C=1,2,3$. Average the logarithm. The slack is exactly the mean relative entropy of B’s conditional distribution from the uniform distribution on the available list. Equality requires uniformity for each observed neighbour pair. This follows from counting with no fitted coefficients.

The [check](entropy.py) finds equality on all twelve openings for each of the [six settings](README.md). B’s probabilities conditional on U and W come from the books. A separate arithmetic control reallocates entries between two neighbour pairs, preserving all three contact patterns jointly and B's marginal. It leaves a deficit of $12\ln2/55$ nats.

## A control run under the repair law

[Prediction](BIAS.md) · [36 signed records and funding cuts](bias.json.gz) · [Independent replay and native comparison](bias.py)

Keep one ordinary circuit after the first 81 entrances on A’s clock. At each of its 55 positions take two entrances by default, including a repeat before advancing. Use the two opposite three-reader biases in the prediction. Each changes eight multiplicities from two to one or three. The laboratory supplies the grants, clearance checks and access to the last doors.

On Level 2 and both bounded Level 202 placements, with both attachments and priorities, every setting gives 110 entrances. All six pair tables of last doors agree. So do each worker’s total receipts and issues, the terminal matrix, and the single and pair frequencies on the five monitored contacts. Yet when U and W both use their selected exits, the number of times B pays U is **6 at reference, 5 or 7 under bias**. The other two doors compensate. Agreement on every pair table leaves this shared three-reader question open.

For two affected neighbour pairs the three counts change from $(6,6,6)$ to a permutation of $(7,6,5)$. For two others they change from $(4,4,4)$ to a permutation of $(5,4,3)$. The other groups stay uniform. Both biases therefore lower the entropy by exactly

$$\frac1{55}\sum_{j\in\{4,6\}}\left((j-1)\ln\frac{j-1}{j}+(j+1)\ln\frac{j+1}{j}\right)
\simeq 0.00763852\ \text{nats}.$$

These controls retain $Q=31/55$ and $V=3/55$. Terminal paths agree with the entire paid response here. The bias cancels in each pair table because summing over the third sign cancels it. It changes the choice between B’s two arms only where both neighbours point away. A terminal path from B then uses the chosen arm and one neighbour. No path from another reader goes through B on those eight positions.

## Which stationarity statement follows?

For a differentiable two-sided family through a saturated reference at fixed $V$, the [stationarity lemma](../../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean#L37-L52) applied to these numbers gives

$$\dot H+\ln(3/2)\dot Q=0.$$

This proves a finite implication for observer comparisons. In the O,U,B,W work construction, compare the three displacement vectors from B to U, O and W. On all six settings their three two-by-two Gram determinants separately equal the pair frequencies. Their full determinant equals $V$. Thus $Q$ is the **sum of three squared parallelogram areas** and $V$ is a squared parallelepiped volume.

The distinction matters. On the rational continuation of the [controlled settings](../../../../../openRSI/switch/control_path/README.md), $Q=V(2a+2c-1)$ with $3ac-a-c=55/3$. At $a=3$ this gives $dQ/da=V/4$ and $dH/da=-\ln(3/2)V/4$. B's midpoint section stays fixed. Those variations [fail the independent payment comparison](README.md) away from the reference. The new biases preserve the paid geometry but have no area change. Neither test identifies $Q$ with the proper boundary area of the [gravity theorem](../../../../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2499-L2508). A changing section with an independent ruler and the same entropy reading remains to be demonstrated.

Run `python3 -IBS entropy.py` and `python3 -IBS bias.py` here. With NumPy and a C compiler run `python3 -IB bias.py --native` to check every signed book and every funding cut under both traversals.

## What if D separates advances and repeats?

Use [D’s signed entries](README.md#locating-repeats) between the matched cuts. On the 36 new drives one ordinary advance per position gives 55 advancing readings, always uniform. The other 55 are repeats. The selected three-reader count on advances is always 3. On repeats it is 3, 2 or 4. All pair tables and the terminal geometry still agree **within each selection** across the three drives. On repeats alone the affected groups change from $(3,3,3)$ to $(4,3,2)$ and from $(2,2,2)$ to $(3,2,1)$ up to order. The conditional entropy deficit there is **0.03138350 nats**, larger than when the two samples are pooled. The deficit of the mixture need not be the mixture of the deficits.

On the five earlier altered drives, both samples separately saturate the contact bound. The multiplicity remaining after removing the advances depends only on U and W. It therefore keeps each observed list uniform. The advancing readings always give the reference shape. **The repeats on their own fail a necessary geometric identity on all five drives**, even where the pair sum agrees with the reference.

Indeed use the [five monitored bonds](../../endpoints/README.md) with the same triple frequency $V=3/55$. If $n$ is the total number of entrances and $h$ the number of repeats, put $r=n/h>1$. The pair ratios on repeats are $a_r=3+r(a-3)$ and $c_r=8/3+r(c-8/3)$. A single Gram matrix requires $3a_r c_r-a_r-c_r=1/V$. The measured residual is
$$3a_r c_r-a_r-c_r-1/V=3r(r-1)(a-3)(c-8/3)<0.$$
Thus entropy saturation alone cannot select that ruler. The two new bias settings preserve the reference geometry even on repeats and fail saturation there. The [separate checks](entropy.py) and [signed control](bias.py) distinguish the two requirements.
