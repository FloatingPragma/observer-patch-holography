# Can two balances give a clock reading?

**At ten fixed delays the payments distinguish both gaps from zero. The two ordinary clocks fail a common rate test.** These are experiments on [Duet Paid](README.md), a modification of Duet on twenty homes. The final law remains open.

The test concerns a signal prepared across the contact book. Its constant mode gives the resting frequency in this experiment. Its other mode is a standing pattern. The split is an instrument setting. No identification of a free particle, mechanical momentum, proper time or gravitational redshift follows from these names.

[Lottery plan](METER_PLAN.md) · [Fixed delays](DELAYS_PLAN.md) · [Clock comparison](CLOCK_PLAN.md) · [Replay](README.md#replay)

## 1 · Substrate

In the blank preparation all homes start with single loads and reserve at the floor. Home 5 has an extra half. For the second preparation use a perfect matching of the contacts. Replace the single loads on each matched pair by a vacancy and a double. Execute all ten strict cancellations with calibrated upper hands. A matching meets any pentagon in at most two edges. Each home gains one reserve half and sees one incident edge with unit squared writing. The matching moves the extra half to the partner of 5. Return it before the first launch. For the third preparation give every home fourteen additional reserve halves before cancellation.

After 5 debits the launch half the uniform post $d$ is 0, 2 or 16. The conserved totals including the flying occupation are 121, 161 and 441 halves respectively. Compare one occupied memory with the same local exchanges as in [the flight experiment](THEORY.md). A tree of contact rotations distributes the launch. The apparatus supplies the rotations and the comparison length. For each distinct launch the code iterates every exchange, reusing the probabilities for identical settings. Each draw is fresh. No home or intermediate slot is read in flight.

Compare the local reflection sign with its launch value. The capture measures sign and home together. On disagreement route the half to 19. Otherwise refund 5. Every hop uses the ordinary Duet gate, including waits. The two net holdings at 5 and 19 are either $(-1,+1)$ or $(0,0)$. Take this reading before 19 pays 5 back. Check all balances and publish the completed cycle before the next release.

The [lottery](meter.py) produced 73,728 cycles, 208,912 transfers and 138,485 waits. The [fixed delays](delays.py) added 46,080 cycles, 138,252 transfers and 92,204 waits. Each transfer count includes any final repayment. In either instrument **the signal costs one half at every frequency**. Its frequency affects who can spend that half. The same data are consistent with a fixed token and a frequency-sensitive switch.

## 2a · Observer measurements and effective fields

### What is the switch measuring?

Let $f$ be the constant unit vector or the normalized projection of address 5 onto the first nonconstant band of the normalized adjacency. Their eigenvalues are $\lambda=1$ and $\lambda=\sqrt5/3$. With the [slot definitions](THEORY.md#1--substrate), $Df=(1-2b-h(1-\lambda))f=\cos(\omega)f$. Projection of $U^jVf$ back onto the positive reflection space gives $Vf\cos(j\omega)$ by the two-step recurrence with initial coefficients 1 and $\cos\omega$. Thus the probability of paying 19 after $n$ groups of sixteen exchanges is

$$
p_n=\sin^2(n\nu),\qquad \nu=16\omega,\qquad
\sin^2(\nu/32)=b+h(1-\lambda)/2 .
$$

Here $\nu$ is in radians per group. The settings give $0\le\nu<0.83$ by substitution. The payment inverse allows the whole interval $[0,\pi/2]$. It cannot resolve aliases outside this band. An independent detector compares the same evolution on a replica with an idle arm. Its positive probability is $(1+\cos(n\nu))/2$. This supplies a calibration on the same memory with a different measurement and independent draws. It is not a second species of clock.

### What the first meter missed

Draw 513 tickets in random order. Stop after the first pair below the initial ticket, meaning at least one of the two is lower. The initial ticket is least among the first $2n+1$ with probability $1/(2n+1)$. Stopping at $n$ has probability $2/(4n^2-1)$. At the limit of 256 pairs, refund an unresolved draw. All 132 such releases remain in the denominator.

The cosine series of $|\sin x|$ has constant $2/\pi$ and coefficient $-4/(\pi(4n^2-1))$ at $2n$, by integrating $\sin x\cos(2nx)$ on $[0,\pi]$. Its absolutely summable coefficients and the telescoping ticket probabilities give

$$
\sum_{n\ge1}\frac{2\sin^2(n\nu)}{4n^2-1}=\frac{\pi}{4}|\sin\nu|.
$$

The missing contribution is between zero and $1/513$. The [reader](weigh.py) gets only the balance pairs. Use simultaneous 99% Clopper-Pearson bounds across eighteen payment counts and include that entire tail. For the independent arm use 65,536 draws per setting at each of eighteen delays. Intersect every cosine lobe using two-sided Hoeffding bounds at combined error 0.01 across the 324 counts.

All eighteen [payment intervals](weigh.json) overlap the corresponding arm intervals. To infer a resting angle without its own detector, subtract $\sin^2(\nu/32)$ at split zero from the same quantity at the chosen split, both in the nonconstant band. The $h$ term cancels. Invert on the positive branch with the full uncertainty of the reference. In the blank the result for split eight is 0.42226 to 0.68233. The split-four interval runs from zero to 0.37861. **All three split-four intervals include zero.**

A common linear payout fraction $c\nu$ remains possible from the separate intervals, with $c$ between about 0.723 and 0.746. In a retrospective comparison at the calculated angles, the best linear coefficient is 0.73840. The actual censored lottery gains 11.98 nats in joint log likelihood. This uses the same eighteen settings for the fit and comparison. It gives no independent evidence for a physical conversion between work and frequency.

### Resolving the two gaps

The follow-up uses only the nonconstant band, with 512 cycles at each of ten specified stops for each post and split. The [inverse](resolve.py) uses the instrument labels and the two net holdings. Form simultaneous 99% Clopper-Pearson intervals on all 90 proportions. Invert every monotone piece of $\sin^2(n\nu)$ and intersect across the ten settings. Retain all components under subtraction. Only then open the earlier constant-mode arm readings. These were already known when choosing the follow-up.

| Post | Split | Rest angle from balances | Earlier arm at rest |
|---:|---:|---:|---:|
| 0 | 4 | 0.22616–0.23293 | 0.22918–0.22927 |
| 0 | 8 | 0.53027–0.53346 | 0.53195–0.53203 |
| 2 | 4 | 0.21833–0.22402 | 0.22210–0.22223 |
| 2 | 8 | 0.51396–0.51733 | 0.51553–0.51572 |
| 16 | 4 | 0.17522–0.18199 | 0.17846–0.17859 |
| 16 | 8 | 0.41249–0.41601 | 0.41425–0.41433 |

Intervals are rounded outwards. All six [reconstructions](resolved.json) exclude zero under the stated mode relation. The ratios in the next table use $\sin(\nu/32)$, the amplitude in that relation. The angles themselves do not scale exactly this way.

## 2b · Observer comparison

For each repayment, read the first local answer of each participant, including waits. Using the last answer would select two ready marks every time. The request to repay precedes the answers. The upper hand sector persists throughout the reserve operations and gives the same answer probability for every ray in it. The next cycle restores the same reserves and uses a fresh capture draw. Conditional on the request pattern this gives binomial first answers within each setting.

The [reader](clocks.py) pools the two experiments. Home 5 sees 16,918, 14,044 and 9,182 ready marks in 17,311, 14,826 and 15,099 requests. Home 19 sees 16,365, 13,605 and 8,886. The [six fractions](clocks.json) have simultaneous 99% Clopper-Pearson intervals. Divide each by its own blank reference with both uncertainties. The combined coverage of the fractions and the separate fixed-delay analysis is at least 98% by a union bound.

| Post versus blank | Home 5 | Home 19 | Split four | Split eight |
|---:|---:|---:|---:|---:|
| 2 | 0.9597–0.9788 | 0.9575–0.9839 | 0.9373–0.9905 | 0.9634–0.9756 |
| 16 | 0.6072–0.6375 | 0.6057–0.6397 | 0.7522–0.8047 | 0.7732–0.7846 |

There is an exact reason for the split. Write $a$ for the reserve increase relative to the same participant in the blank and $w$ for the extra incident squared writing. Both native upper hands respond by $e^{-a/32}$ per offer. The signal responds by $e^{-(a+w)/64}$ per fixed comparison in the finite difference coordinate. These factors agree **if and only if $a=w$**. The first cancellation gives $(1,1)$. Adding reserve gives $(15,1)$. Even an unlimited sample cannot restore the common factor there.

This excludes one unchanged conversion between these two particular instruments across the three preparations. A preparation-dependent relation between their opportunities remains possible. No local record here fixes that relation along a moving observer's path. A common response under an imposed calibration would still leave the physical identification of proper time open.

## Records

The SHA-256 values refer to the uncompressed UTF-8 bytes.

- [Lottery](meter.json.gz) — `62863961157df117cd5f16c0c22a50904303d139caa48bd1b0a08c1d6d42df55`
- [Fixed delays](delays.json.gz) — `3277067a28abd36f5dd8d4547c53156e565bc62ee70c3c0e9089ffc57a383d59`
