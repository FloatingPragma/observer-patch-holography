# Three clocked outputs distinguish a static law from a propagating scalar field

**The same grants give the static ring response on three adjacent receivers. When the receivers keep the dates, eight readings predict −16 for a ninth under a single local scalar equation. The observed value is −6.** The discrepancy has a measured origin. Sorting the pulses by the central station's first payable door restores a local relation in each of three groups, down to every arrival bin. [Bilateral books on Level 202](level202.json.gz) · [Complete Level 1](level1.json.gz) · [Independent replay](read.py)

### 2a, 2b · A timed comparison on the same guide

Call the six ring positions 0 through 5. On Level 202 the adjacent outlet receivers at 5, 0 and 1 are **32676871, 32670726 and 33358343**. Each gets its first receipt from its own independently funded motor before any release. On all three direct calibration shots a single contact registers after one calibrated interval. On the second timing program the motors pay three, one and two times per interval respectively, in reversed service order. They each run through the same number of turns on the corresponding blank. The receivers hold their deposits. The motor permissions and intervals are supplied laboratory calibrations. The time observable is each receiver's own count of motor receipts.

Start with each of the 320 recurrent openings of the [single-grant experiment](../../README.md). On each, issue eight grants at ring positions **2, 3, 2, 4, 3, 3, 3, 3**, one per 16 calibrated intervals. The ring keeps every change to its doors. Each grant settles before the next is admitted. Repeat with the five admissions at station 3 delayed by one real motor interval apiece. The source labels identify 33363969, 33360896 and 32674305 on Level 202. The independent reader pairs every payment with a receipt, checks all eight continuing trajectories against separately recorded single releases at their resulting openings, and scores the actual outlet clock books. Both protocols and both levels reproduce the readings. The native Level 202 acquisition agrees on collars of widths four and six. [Protocol](PLAN.md) · [Acquisition](acquire.py)

For a source column and receiver row, count arrivals of that grant as a function of the local delay $t$ in calibrated intervals. Misses contribute zero. The gain $G(z)=\sum_t N_t z^t$ is in counts per 320 launches. The 16-interval slots include every science delivery. $G(1)$ counts all arrivals. $G(i)$ weights successive delays by $1,i,-1,-i$ repeatedly. This uses integer counts in four date classes. It requires no optical phase measurement. Repetitions of one source in the same eight-grant train have identical histograms on the full enrollment.

| Receiver | Totals from 2, 3, 4 | Quarter-cycle contributions from 2, 3, 4 |
| --- | --- | --- |
| 32676871, outlet 5 | 16, 24, 56 | 8, 0, −6 |
| 32670726, outlet 0 | 24, 16, 24 | −20i, 8, 0 |
| 33358343, outlet 1 | 56, 24, 16 | −54, −20i, 8 |

At clearance the centre satisfies $3G_0=G_5+G_1$ for each remote source, as [the independent static operator](../../../README.md) predicts. At the quarter-cycle frequency the three-by-three determinant is **320**. With the other eight entries fixed, setting the top-right to **−16** would give zero. A separate timing intervention shifts the phase of the middle column by $i$ simply by admitting its grants one interval later. Across the eight actual releases the three clock contrasts then read **10, 0, 0**, compared with **10, 40−40i, −100−100i** without the delay. A zero contrast still allows positive arrivals in opposite date classes.

### What a local field would have to predict

Assume a common linear, time-translation-invariant scalar variable at each ring station, with arbitrary causal temporal memory. Allow separate, direction-dependent couplings on the two neighbouring bonds, arbitrary local source and receiver filters, and local prompt response. Across the three remote sources there is no forcing at the central station. Its nontrivial equation gives one common linear relation among the three rows of latent responses. Their determinant therefore vanishes. Local linear receiver filters multiply rows and preserve this conclusion, including zero gain. A direct source-to-same-site readout adds nothing to this disjoint block. This is an identity of transfer functions; a zero of an internal coefficient at the particular frequency cannot undo it when the complete measured responses are finite polynomials. [Finite row-dependence theorem](LocalResponse.lean)

The measured determinant tests the homogeneous equation even without knowing its coefficients. If every complex matrix entry can change by at most $e$ counts, a singular fit requires $e\ge80/257$ in at least one entry. To see this, if $(G+E)v=0$ for $v\ne0$, apply $v=-G^{-1}Ev$ and sum the absolute components. Each component of $Ev$ is at most $e\sum_j|v_j|$. Here the absolute cofactors sum to 1,028 and $|\det G|=320$. The held-value difference of ten counts uses the eight other entries as exact standards.

### An observer can locate the mixture that defeats the scalar fit

Before each admission, identify the first payee that a separate grant at station 0 reaches on the matched opening. That first job was actually bought in the independent 320-opening survey. Carry the opening forward through the measured books between admissions. For each source, and separately for either timing and either delayed train, the receiver histograms satisfy the following exact readings. $N_j(t)$ is the count in one outlet's bin on that enrollment.

| First payee at 0 | Openings per source | Count identity at every delay |
| --- | ---: | --- |
| Ring station 5 | 144 | $N_0(t)=0$ |
| Ring station 1 | 88 | $N_5(t)=0$ |
| Exterior catcher 6 | 88 | $N_0(t)=N_5(t-1)+N_1(t-1)$ |

Each group thus has a rank-deficient remote response at every frequency. Pooling any two of these three entire door groups already gives a nonzero quarter-cycle determinant for this block. The positive result identifies one separately readable feature of the preparation sufficient to restore the three conditional relations. It does not construct a scalar field on the whole ring within each group.

The experiment excludes one common scalar, nearest-neighbour, linear transfer for these **count** readings. A preparation-dependent guide already fits them. A transverse vector field, a nonlocal receiver or square-law detection of a scalar amplitude would require different tests. In particular $X_0=X_5+X_1$ with amplitude rows $X_5=(1,0,1)$ and $X_1=(0,1,1)$ gives three **intensity** rows with nonzero determinant. The static mass-support result survives on its domain. Identifying this timed signal with a quantum of the electromagnetic field would require coupling and polarization measurements on the same source.

Run `python3 -IBS read.py` here and `python3 -IB acquire.py` in the law's scientific environment.
