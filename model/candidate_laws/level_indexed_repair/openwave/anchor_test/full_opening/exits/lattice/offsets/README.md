# Waiting can imitate a decay at every lag

**2a · OW-03 and OW-30.** Observer 32 reads a squared loop current. On 54 releases one can insert random waits that leave every issue in order, preserve the fraction of time spent at each reading and give exactly the correlations of reversible diffusion at **every** lag. Three readings still rule out reflection positivity. The waits are a mathematical control. The books supply no such clock.

## The measured issue clock

Use the [two loops and 150 discharges](../clock/README.md) at complete Level 0 opening 1744, setting 2. At the first issue of 32 following receipts that include payer 21, take the recorded past and count new issues around the two loops since the last such mark, with direction signs. Square their summed current. Hold this number through each further issue until the next mark. Repeat separately for payer 25. The comparison uses pooled signed books.

Each record contains four measured repetitions of three marks spaced over six issues. Average over the first six issue origins in each record. Shifting the start within the repeating stretch preserves the joint distributions. The checker uses actual subsequent issues through lag 12. Write $C_k$ for the centred correlation at lag $k$. The six-issue period gives three possible nonconstant Fourier terms
$C_k=\sum_{j=1}^3 w_j\cos(2\pi jk/6)$.
Use only $C_0,C_1,C_2$ to determine the weights. They are nonnegative and predict lags 3–12 exactly. These are retrospective continuation tests on overlapping records.

| Issue records | Nonzero frequencies | Reversal preserves the whole word up to a shift | No consecutive changes |
|---:|---:|:---:|:---:|
| 26 | 0 | yes | constant |
| 122 | 2 | yes | yes |
| 18 | 2 | no | yes |
| 54 | 3 | yes | no |
| 80 | 3 | no | no |

All 274 varying readings give **negative** $C_2$, impossible for a positive mixture of Euclidean decays. All have multiple harmonics on this clock. In the 140 with separated changes even inserting arbitrary waits between issues cannot give a positive decay mixture while preserving stationarity and a positive change rate. Consecutive differences still have zero product. Thus $C_0-2C_1+C_2=0$, whereas a decay mixture integrates $(1-\lambda)^2$ on $[0,1]$. Zero forces a constant.

## What survives arbitrary offsets and waits?

Consider a stationary extension of a repeated nonconstant three-mark reading. Allow correlated random waits, even ones depending on the values. Each mark must occupy at least one sample. Pick a value occurring once in the three marks, call it X and group the others as Y. The order is XYY up to rotation. **XYX is impossible**, even after extra copies of any mark. With a positive change rate, stationarity gives $p(XY)=p(YX)>0$. Reflect through the central sample, using the indicators of Y there and of Y there followed by X. Positivity requires

$$p(Y)p(XYX)-p(XY)^2\ge0.$$

The left side is strictly negative. This covers every varying record above and any nonconstant scalar function of the three phases, separately per preparation. The test concerns a time-even reading. A clock that can skip marks, samples chosen differently for each lag, and readings between events are outside this implication.

## A control that passes every two-point test

For both orders of the two grants, the payer-21 record is **4 1 1 1 1 1**. Let X denote 4 and Y denote 1. Keep every issue, giving each at least one tick of a hypothetical finer clock. Alternate independent X and Y runs with integer lengths having probability generating functions

$$
A(z)=\frac{56z+z^2+z^3+z^4-9z^5}{560-494z+z^2+z^3+z^4-19z^5},
\qquad B(z)=\frac{z^5}{56-55z}.
$$

These are supplied waits on a periodic extension. For $A$, the first five nonzero coefficients each exceed half their predecessor. The recurrence maintains this bound since $494-2-4-8>560/2$ and the fifth previous coefficient contributes positively. Both series converge beyond one and sum to one. Their means are 12 and 60. Divide the Y run into five positive issue lengths, giving the excess over five to one uniformly chosen issue. Thus **every issue has mean duration 12**. Choose a stationary origin by weighting the run containing it by length and taking a uniform position within it. The binary value sequence is reversible because successive run lengths on either side have independent alternating laws.

Given X at the origin, the delay to Y has generating function $z(1-A)/(12(1-z))$ by counting the possible remaining lengths. Multiply by $(1-B)/(1-z)$ for occupancy during that Y run and by $1/(1-AB)$ for further cycles. Since the stationary fraction of Y is $5/6$, the generating function for $1-C_k/C_0$ is

$$
\frac{z}{10(1-z)^2}\frac{(1-A)(1-B)}{1-AB}
=\frac{z}{10(1-z)(1-9z/10)}.
$$

Hence $C_k/C_0=(9/10)^k$ exactly on the supplied ticks. The forbidden triple still distinguishes this from a reflection-positive process. Returning to 32’s actual issue count restores the measured periodic correlations. Neither a physical decay rate nor a particle energy follows.

**What if the clock misses issues?** A stationary two-state chain with switch probabilities $1/12$ from X and $1/60$ from Y has the same marginals, reversal symmetry and every one of those correlations. Detailed balance and eigenvalues 1 and $9/10$ give positive transfer. It predicts XYX with probability **1/4320**. One Y sample can cover all five Y issues only if the instrument sometimes skips issues. Three samples distinguish these two accounts in principle.

Run `python3 -IBS read.py` here for the signed records, withheld lags and polynomial identity.
