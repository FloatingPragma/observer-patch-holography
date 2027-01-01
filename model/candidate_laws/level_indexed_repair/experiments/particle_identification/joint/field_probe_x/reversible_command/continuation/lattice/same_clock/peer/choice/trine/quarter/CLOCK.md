# The sign of the clock rate

**2a and 2b · Opposite inputs, the same gate choice.** A half turn looks the same in either direction. The [third receipt](README.md) makes direction observable. If the clock rate comes from the entropy slope of the input’s own Z population, reversing the populations reverses that rate. On a common modular interval it predicts the wrong answer for the opposite pole.

| Observer’s reading | L+ input | L− input |
|---|---:|---:|
| Z positive, either order | 1/4 | 3/4 |
| After the switch, L has the input sign | 5/8 | 5/8 |
| After the switch, M has the input sign | **1** | **1** |
| After the switch, N has the input sign | 1/4 | 1/4 |

Each column uses 32 registrations for each measurement. There is no inferred elapsed time in these counts. The [check](check.py) uses both signs on all three placements.

## What a shared modular time predicts

Work in the [positive representation](PROOF.md). Let $K=-iXYZ$, a central involution after complexification, and $\kappa=\operatorname{tr}(\Omega K)$ between −1 and 1. The maximum entropy reference **on the measured factor** at fixed positive Z population $p$, with the remaining weights unchanged, is
$$
B_p=\Omega[I+(2p-1)Z].
$$
It is the diagonal reference used in the [earlier comparison](../CALIBRATION.md). Conjugation by $B_p^{is}$ sends $X$ to $X\cos\theta+KY\sin\theta$ with $\theta=s\log((1-p)/p)$. This is a hypothesis about the physical operation. The gate protocol itself just selects a preloaded instruction.

For either pole of L, the chance that M returns the input sign under this hypothesis is
$$
P=\tfrac58+\tfrac38\kappa\sin\theta.
$$
Indeed the Z component contributes $1/4$ to the signed mean. The transverse components contribute $3\kappa\sin\theta/4$. The L reading replaces $\kappa\sin\theta$ with $\cos\theta$ and loses the sense of rotation.

For $p=1/4$ and $3/4$ the angles are opposites for every common $s$. This remains true after averaging with any shared distribution of intervals independent of the input. Consequently

$$
P_+ + P_- = 5/4 .
$$

The observers report 2. Fitting the positive input exactly predicts **1/4** for the negative input. Even the best compromise misses at least one by **3/8**. Choosing an additional full revolution does not change the test. Reversing the sign of the time parameter for one input changes the calibration.

## Which local records could supply different intervals?

At M, the buyer’s two earlier receipts and intervening payment have the same distribution on the two poles. At the gates, each receives, pays once, then receives. Even retaining the labels, the three-entry books of **any two** gates have the same distribution on both poles. All three together have eight possible joint words. Their two frequency tables overlap on 16 of 32 registrations, giving total variation 1/2. The [payment audit](read.py) checks these statements.

Allow separate distributions of $s$ for the two poles but retain the displayed response of the prepared ensemble at each assigned interval. If their total variation is $d$, a function in $[-1,1]$ has expectations differing by at most $2d$. Thus the sum is bounded by $5/4+3d/4$. Exact agreement requires **disjoint** time distributions. A common randomized conversion of the three gate books alone cannot increase their total variation above 1/2, so even that conversion would miss one response by at least 3/16. The receiver prefix alone, or a pair of gate books alone, has $d=0$.

This bound assumes that timing acts on the same input ensemble at each interval. Conditioning on a hidden ticket can instead change the ensemble. Neither the bound nor the experiment rules out that possibility. The gate observations are private diagnostics. They are unavailable to the exterior detector.

## Which choice remains?

A fixed reference at odds three and one common quarter-turn parameter fits the entire enrolled table. More generally, the data determine only the angle modulo full turns. Under this modular hypothesis, certainty on M forces $|\kappa|=1$ and a definite sine of magnitude one. A reference with equal populations cannot do that. A mixture of the two complex orientations with equal weight would give 5/8. An independently selected reference, its time scale and its orientation remain to be measured.

### A flat reference and a general test

Mix two blocks of L+ with one of Z+. This gives equal Z populations. On this pool a maximum entropy reference at the signal’s own population generates zero motion for **any** duration. The observer sees the positive M fraction rise from 1/2 to 3/4. The [checker](check.py) obtains both values from the three incoming marks.

More generally suppose the reference depends **continuously** on the signal’s Z population alone and generates rotations about the same Z axis. Give L+ a fraction $0<w\le1$ and fill the rest with either pole of Z.

| Other component | Positive Z fraction | Switched M probability by pooling |
|---|---:|---:|
| Z− | $w/4$ | $w+(1-w)3/4$ |
| Z+ | $1-3w/4$ | $w+(1-w)/4$ |

The Z component is stationary under any such rotation. The L+ term must therefore attain its maximum for **every** population $0<p<1$. For a common nonzero parameter, the allowed angular rates are one signed quarter turn plus full turns divided by that parameter. A continuous function on this interval taking values only in that discrete set is constant. With common independent timing noise, intersect the probability-one conditions for a countable dense set of fractions, then use continuity. Thus even a freely chosen continuous rate depending only on input population must be a **fixed rate**. This deduction uses affine mixing of the measured blocks, with no additional runs.

The controlled experiment supplies neither a quiet physical reference nor a calibrated interval or work measurement. A prediction in seconds or joules requires independent evidence connecting all three to these same records.
