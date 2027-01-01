# Can one clock predict the answer at a different observer?

**2a and 2b · Driven optical experiment, bounded Level 202.** Three ways of weighting N’s commands admit a common distribution of elapsed times in the [proposed quantum calibration](../README.md). After an extra inquiry, the same rule predicts W’s joint answers and which payments Z repeats. The fourth weighting breaks **every** such common distribution. When Z paid its buyer, the chance of paying that buyer again was **43/128**. The lowest prediction is **83/128**.

These are retrospective tests on one programmed set of commands with four choices of weights. The four decay rates come from changing the weights. They give no evidence of four physical modes.

## Three readers

1. **N (33358336)** reads $(A,B)$ every 14 new receipts in the [original tour](../../later.json.gz). Each command chooses two donors, using the second twice. Give N zero weight as a chosen donor. Weight each two-command window by the product of the four choices’ weights in the table. Keep the other grants and the restoration procedure. N measures the correlation of $3[B=0]-1$ after one and two commands.
2. **W (32670721)** reads N’s marks in the [registered tour](../../peer/probe.json.gz). After each command a fixed inquiry PNNWWPNNWP adds five receipts at N and three at W. W’s [three payments from N](../../peer/PROBE.md) identify the joint answer. N can also distinguish it before the inquiry, using local entries through receipt seven of the command. The short tour gives 124 such prefixes. They predict all 2,305 long answers.
3. **Z (33358343)** uses the [fifth issue](../../peer/README.md#what-z-can-check-without-a-laboratory-clock) after its last matched receipt of each inquiry. It pays buyer 33358340 for exactly one B per A, namely 2 for A=1 and 0 otherwise. The other answers pay N. The issue tests the door ready at inquiry close, since no grant goes to Z during the inquiry and its doors cycle in threes. The checker locates the receipt by the matched payment ordinal. The last inquiry has no fifth issue to score. Both windows needing a missing endpoint have zero weight.

Z’s numbers below count windows starting with a buyer payment, then those also paying the buyer one or two commands later. They are integer weights, with overlapping windows. Both mounts replay the same commands.

| $k$ | Donor weights W, P, Z | N correlation $r_k$ | Start | One later | Two later | Predicted survival after one |
|---:|---|---:|---:|---:|---:|---:|
| 1 | 1, 1, 4 | 1/4 | 3,888 | 1,944 | 1,458 | 1/2 |
| 2 | 1, 1, 2 | 1/16 | 768 | 288 | 258 | 3/8 |
| 3 | 3, 3, 2 | 1/64 | 12,288 | 4,224 | 4,098 | 11/32 |
| 4 | 5, 5, 6 | 1/256 | 196,608 | 66,048 | 65,538 | At least 83/128 |

## The proposed clock

Write $\Pi$ for averaging B at fixed A. The [donor increments](../../../MODES.md) leave A fixed here. Both B directions have equal frequency, with $r_k=4^{-k}$. N's triple counts give the one-command transfer $\Pi+r_k(I-\Pi)$ and its square at two commands. Use one Euclidean unit per command. Reading this transfer as an exponential gives $H_k=k\log(4)(I-\Pi)$ on the conditioned reports.

Test the same sharp conditioning and generator [as before](../README.md). In real time each command has duration $t$ drawn afresh from **one law for all four weightings**, independent of the answer and of the action. Absorb the action scale into the units. With $\theta=t\log 4$, the propagator $\Pi+e^{-ik\theta}(I-\Pi)$ gives B repetition probability $(5+4\cos(k\theta))/9$.

**How to include the inquiry.** Suppose it lets the same generator run for an additional positive duration without changing or steering it. Treat Z’s buyer question as a reading at its close. The short tour gives perfect preservation of that question from N through the inquiry, including on (0,0). At $k=1$ this requires a whole number of phase turns on every inquiry with positive weight. Thus its propagator is the identity for all integer $k$ if the inquiry duration law transfers. A continuing diffusion with this same positive decay rate would give $(1+2\exp(-t\log 4))/3<1$ for every positive inquiry duration. A diffusion that stops during the inquiry survives. The inquiry actually restores the doors by design. Its duration and interpretation as free evolution are assumptions.

## One successful fit and a bound on all fits

Match the first three unextended B repetition probabilities $(1+2r_k)/3$. Thus $c_k=\mathbb E\cos(k\theta)=(3r_k-1)/2$. No single duration works since $c_2\ne 2c_1^2-1$. A common random duration does work. Take $X=\cos\theta$ equal to $1/4$ with probability $2/3$ and $-7/8$ otherwise. Use the positive principal angles, for instance. Keep that choice for the longer tour. With sharp readings at each cut, all 729 W triple counts at each of the first three weightings agree. Z’s buyer survival is $(1+2r_k^j)/3$ after $j=1,2$ commands, as recorded. W and Z verify the transfer of the same information through a supplied inquiry. Their counts depend on the same commands as N’s.

**The fourth test.** The first three cosines give moments of X of $-1/8,19/64,-109/512$. Every distribution with those moments obeys

$$
0\le\mathbb E[(X^2+5X/8-7/32)^2].
$$

Expanding and using $\cos(4\theta)=8X^4-8X^2+1$ gives $c_4\ge107/512$, hence the buyer survival bound $83/128$. The displayed two-point distribution attains it. A different calibration per weighting, timing correlated with the commands, or different post-measurement preparations could evade this comparison.

**Allowing errors in all four predictions.** Let $p_k$ be the predicted one-command survival. Even if we refit all four with the gap ratios held fixed, the same square gives

$$
85p_1+61p_2+40p_3+16p_4-179/2
=\tfrac{512}{9}\mathbb E[(X^2+5X/8-7/32)^2]\ge0 .
$$

The measured weighted sum is $169/2$. Since the coefficients sum to 202, at least one absolute error must be **at least $5/202$**. This is a deterministic bound for these census weights.

Run `python3 -IBS check.py` here for [the exact calculations](check.py). No physical seconds or independent excitation energies have been inferred.
