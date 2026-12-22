# Individual return-leg clock histories

## Frozen protocol

Before running these independent trajectory streams, I fixed the home clock, the four boards, original near/far shell definitions and the following timing test. The existing geometry and the older round-trip study are known. This file's protocol prefix is hashed by the replay.

For each 1-, 20-, 80- and 320-cell board, use the three original far hop radii from source 0. Launch a single retained sharp sector marker at an independently uniform remote address of that shell. At each epoch offer one uniformly selected original matching. Read the crossed SWAP sign and the two retained output sectors on the marker's offered seam. An unequal pair gives four equally likely joint sign/destination records; a matchless marker stays. The home observer counts **every matching incident to its site**, including the final marked arrival, and no other matching. Stop at first arrival. If the home count reaches four times the number of ports first, record a timeout. Keep starting addresses, recorded return ticks or timeout and total elapsed matching offers for all originals. Preserve representative literal local sign/return histories.

Use independent PCG64 laboratories 200901 and 200902 with 1,024 original starts per shell and per lab. Compare completion fractions at home counts floor(n/4), n and 4n with a separate backward first-arrival calculation on the actual labeled schedule. Compute that prediction from the local transfer coin and home membership of each matching. A separate unrestricted timing equation checks any published inward-leg means after generating the trajectories. A simultaneous 99% Dvoretzky–Kiefer–Wolfowitz band over 24 cohorts bounds every CDF threshold, including the censoring point, and bounds the restricted mean by four times n times the CDF radius. Report each tail. The truncated sample does not estimate the mean duration beyond censoring. This test uses a recorded time and no potential, fitted distance or Green entry to generate an event.

## Results

In 24,576 individually simulated starts, both laboratories recovered the predicted fractions that arrived before each of the three registered home-clock cutoffs. The largest discrepancy was 0.04551 in completion probability. The 99% simultaneous allowance is 0.06434. Every marker that arrived made a sharp sector read at home on an incident offer. The receipt stores its final neighbour, SWAP sign and included home tick, as well as each timed-out marker's start and elapsed offers. The simulator uses the whole schedule to run the apparatus. The reported duration uses only the locally counted offers. [Individual event records](trajectories.json) · [Simulation and timing equations](trajectories.py)

| Cells | Tested remote shells | Local offer cutoffs | Returns at the farthest tested shell by the last cutoff, A / B out of 1,024 | Predicted return fraction | Still out, A / B at that shell |
| ---: | --- | --- | ---: | ---: | ---: |
| 1 | 1, 2, 3 | 3, 12, 48 | 827 / 834 | 0.81978 | 197 / 190 |
| 20 | 3, 5, 6 | 60, 240, 960 | 439 / 443 | 0.43335 | 585 / 581 |
| 80 | 8, 12, 16 | 240, 960, 3,840 | 262 / 258 | 0.27938 | 762 / 766 |
| 320 | 16, 24, 32 | 960, 3,840, 15,360 | 223 / 249 | 0.22269 | 801 / 775 |

For an independent timing calculation, let S and H be the off-home transition matrices for silent and locally counted offers, each including its offer probability. Let h be the probability of landing at home on the next offer. An arrival necessarily occurs on a counted offer. With the zero-tick CDF equal to zero off home, the finite recursion is (I − S)Fₖ = HFₖ₋₁ + h. It sums every possible string of silent offers. Since each row of S sums to at most one minus the home-offer probability, the positive inverse bounds the numerical error. The largest accumulated allowance was 2.27 × 10⁻¹⁰ in completion probability. The calculation used the same uniformly sampled shell populations as the individual launches.

At 32 hops on the largest board, the mean time including each timeout at 15,360 offers is 13,892.50 in A and 13,520.94 in B. Its independent prediction is 13,706.58. The unrestricted hitting equation gives 59,386.73 local offers, illustrating the weight of the unresolved tail. The unrestricted means on all 12 shells agree with the archived inward-leg calculations within 7.28 × 10⁻¹² local offers. This establishes the local-clock timing protocol on the specified transfer instrument. Relating that duration to spatial length and electric coupling requires the field and rod evidence of the parent experiment. [Original inward-leg means](../return_rod/results.json)

Replay from the repository root.

~~~sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_20.return_leg_field.trajectories
~~~
