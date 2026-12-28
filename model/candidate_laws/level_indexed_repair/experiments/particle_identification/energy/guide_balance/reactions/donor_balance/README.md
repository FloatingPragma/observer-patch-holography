# Comparing two donors through one gate

Two different sources feed the same inlet on the guide to observer 1841. Across **24 four-flight comparisons**, changing the source changes only the books inside its three-station chamber. Changing from joint to serial release leaves those three books intact. In every case the chamber sends exactly one payment to the rest of the guide. The gate receives it on credit 1. This permits a relative-inertia test even when distant forks elsewhere in the guide interact. The comparison requires a calibration of any impulse that depends jointly on the donor and the release schedule. Two funded probes make such a dependence visible in 1841's own unmarked book. [Four-flight reader](check.py) · [Original unmarked flights and capture work](../../README.md)

## 2a · The isolated source chamber

Choose an inlet and two alternative donors A and B at that inlet. Fix a companion donor at a different inlet. Compare a joint release with a serial release in which the varied donor always goes first. The companion waits for 1841's first receipt in the serial trials. The varied donor receives its grant at its own opening in all four trials. Exterior observers keep their admission records, including which companion waited. The source chamber includes A, B and their common neighbour.

| Inlet | Donors A, B | Only chamber payment | Issuing clock | Receiving clock |
|---|---|---|---|---|
| 0 | 2027, 2011 | 2004 → 2007 | entry 2, credit 1 | entry 1, credit 1 |
| 2 | 1835, 1913 | 1900 → 1903 | entry 2, credit 1 | entry 1, credit 1 |
| 4 | 1875, 1977 | 1964 → 1967 | entry 2, credit 1 | entry 1, credit 1 |

Every crossing is ticket ordinal 1 with a zero payload. There is no returning payment through capture. At each schedule the exterior books and all post-capture work challenges agree across the donor swap. The inside books and grant agree at fixed donor across schedules. These checks cover both companions at both other inlets, on both lead settings. Each paired flight still has one funding assignment. The varied donor arrives at its companion's solo entrance in joint release and at its own solo entrance in serial release. Counting captures or summing their spendable work gives the same result in either case.

### Which guide-impulse assumption is sufficient?

For a signed reading define its contrast as (A minus B on joint release) minus (A minus B on serial release). Allow an arbitrary response of the *entire* source chamber to its preparation, admissions and compact books, and a second arbitrary response of the *entire* exterior to its own. The sum has exactly zero contrast. The exterior can combine every pair of forks and use the companion's release order. The crossing ticket can contribute an arbitrary fixed response. This cancellation also permits an arbitrary donor-dependent launch contribution that repeats across schedules. A controller that sends the altered donor's identity to the companion, a clock carried independently across the cut or an extra signal that distinguishes the two donors can change the comparison. The claimed isolation refers to the measured books and admissions.

Suppose each incident keeps one mass coefficient during the four flights and has projected terminal momentum equal to that coefficient times the proper velocity of its exit in a common frame. If the varied inlet and the companion inlet have projected velocities $u$ and $v$, the outgoing momentum contrast is $(m_A-m_B)(v-u)$. Momentum balance equates it to the contrast of total incoming momentum plus the signed guide impulse. Separated contributions cancel as above. If an independent measurement bounds the absolute remaining contrast by $E$ and bounds $|v-u|$ below by $d>0$, then **$|m_A-m_B|\leq E/d$**. An exactly separated balance with distinct velocities gives equal masses within the inlet. If at least two of the three terminal velocity vectors differ, every inlet has a distinct partner for this comparison. Masses may still differ between inlets. [Checked finite implications](DonorBalance.lean)

There is currently no calibrated numerical $E$ or $d$ on these records. For example, assign arbitrary positive masses, take the incident momenta from their solo velocities and add $(m_{i}-m_{j})(u_j-u_i)$ to the guide impulse only in joint release of donors $i,j$. This restores balance for the observed exchange at any mass difference. Distinguishing that account requires measuring the term that mixes source and schedule.

### Two controls that break isolation

The [four-bit donor detector](../in_flight/donor_readout/README.md) supplies a control for information crossing the gate. Count whether the first receipt at 1841 carries A's solo mask. Only A-first serial has this mark. The contrast is −1 in all 24 comparisons. The ordinary funding and paid work still agree. These are supplied marks.

An unmarked work instrument gives a second control. Use the [during-passage probes](../in_flight/README.md) at 1896 and 2000, which each add a grant when the gate pays. Vary inlet 2 between donors 1835 and 1913, keeping either inlet-0 companion. The two probes change how the inputs can reach the receiver. Both detector outcomes below are **positive receipts**.

| Guide and release | Second payer at 1841 for 1835 | Second payer at 1841 for 1913 |
|---|---:|---:|
| Long, joint | 328 | 328 |
| Long, inlet 2 first | 328 | 1888 |
| Short, joint or inlet 2 first | 1846 | 1846 |

On the long guide, counting a payment from 328 on 1841's second credit gives a contrast of −1 for either companion. The short guide gives zero. Across the 16 tested donor swaps on the funded two-inlet apparatus, at least one exterior book changes every time. In the long, 1913-first trials the two possible funding orders at 1841 are **(1913, 1896)** and **(1896, 1913)**. One of the two payments must draw on the probe. The other original donor cannot fund either receipt. This independently resolved signal measures the response to added work. A calibration that treats its value as undisturbed recoil would change the inputs to the momentum balance.

Run `python3 -IBS check.py` here. The reader matches both endpoints of every ticket against the existing unmarked, marked and funded archives. From the repository's `Lean/` directory, run `lake env lean ../model/candidate_laws/level_indexed_repair/experiments/particle_identification/energy/guide_balance/reactions/donor_balance/DonorBalance.lean`.
