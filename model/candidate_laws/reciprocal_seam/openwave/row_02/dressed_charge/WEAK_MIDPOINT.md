# Can we weigh the negative on the very releases that deliver spin?

**Yes, and the two readings can come from different parts of the apparatus.** Z can record the exact slot of one negative single, operate a scale there and return the single to that slot. R and T still violate the CHSH bound of two for every scale outcome in the test. Halving the gain doubles the inferred inertia. The spin correlation requires coherence among the remaining configurations at the ends.

[Experiment](weak_midpoint.py) · [Independent spin, reset and distance tests](test_weak_midpoint.py) · [Single-negative detector](WEAK_RELAY.md) · [Launch and spin axes](WEAK_POLARIZATION.md)

## Two releases separated by a measurement

Use the [same three-contact preparation](WEAK_POLARIZATION.md#which-observer-keeps-which-record) on replicas of booking 79044661257994, `20261203-electric-seams-v1/level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. R 1553752999 keeps the reference. Give the release 24 exposures on the neutral exchange standard. Park the whole release, including prices. Require [the four charge and load steps](WEAK_RELAY.md#which-negative-is-present) for Z 1553752996 and require the L at its port 1. This succeeds with calculated probability .04148723. The two other exposed positions at Z and both other relays are now vacant.

After the local operation below, give the original 74 exchanges and sharp field another 24 exposures. R requires the uniform D and T 1553752644 the full minimum U,L,L doublet line. R and T choose their settings after this joint flag. For the reference use the normalized directions $(4,7,6),(9,-2,-3)$ and for T the normalized combinations $(-5,-11,-1),(-8,2,-9)$ of its three [charge axes](WEAK_POLARIZATION.md#how-to-use-charge-probes-alone-at-t). Weight the four sign products by $+,+,+,-$ respectively. The waits and rounded axes follow an exploratory search over the [ten release times](WEAK_RELAY.md#what-survives-at-the-relay) and nine positions. The choices were fixed before drawing counts.

With no extra operation at Z, both flags succeed about 3.7195 times per trillion launches. The slot flag alone already leaves a spin signal.

| Extra record | Simulated arrivals | CHSH interval |
|---|---:|---:|
| None | 2,145,727 | 2.4258 to 2.4544 |
| Copy both endpoint arrangements at the pause | 2,599,151 | −.0147 to .0113 |
| Copy R's reference sign | 2,145,326 | .5409 to .5695 |
| Park electric prices on both legs, no copy | 3,655,445 | .2925 to .3144 |

## Insert a scale at Z

With external operations parked use local slot order (3,8,1). Supply a coherent control of four equally weighted permutations taking the occupied slot to indices 0,1,1,2. Require the control to return to the uniform superposition. The squared norm is $6/16$. The three amplitudes are now $(1,2,1)/\sqrt6$. Count unsuccessful preparations. The two internal edges suffice to implement all these permutations. No external field is changed.

Use the [three-slot scale](WEAK_RELAY.md#the-scale-and-its-work). Estimate the principal impulse slope and speed slope on independent copies passing the slot and preparation tests. In the joint comparison, apply a phase $\pi X/2$, expose just the local exchanges for one calibrated unit and read the slot. For **every** result restore the occupied slot to port 1 by the corresponding inverse routing before the second release. The scale clocks, controls, slot comparisons and resets are supplied. They do work. Their durations are separate from the two release times.

| Gain | Speed slope | Inertia in exchange exposures per squared slot |
|---|---:|---:|
| 1 | .66643 to .66695 | 1.49937 to 1.50054 |
| ½ | .33309 to .33361 | 2.99753 to 3.00215 |

| Gain | Slot read | Arrivals | CHSH interval on these arrivals |
|---|---:|---:|---:|
| 1 | 3 | 8,637 | 2.2248 to 2.6741 |
| 1 | 8 | 314,862 | 2.4136 to 2.4881 |
| 1 | 1 | 480,833 | 2.4140 to 2.4743 |
| ½ | 3 | 35,910 | 2.3542 to 2.5746 |
| ½ | 8 | 471,529 | 2.4127 to 2.4736 |
| ½ | 1 | 295,851 | 2.4089 to 2.4858 |

## Why the readings separate exactly

Index the 5,096 endpoint configurations by $k$. Let $L_{kj},R_{kj}$ be the half-release amplitudes to the specified slot and endpoints starting from angular column $j$ at the sender and receiver respectively. Include the opposite uniform double. The signed generator is real symmetric in the placement chart. The final amplitude with the original spin launch $A$ is
$$
 Y=R^\top L A.
$$
The second leg uses a transpose because it evolves forward for the same duration. A copy of both endpoints at the pause turns the sum over $k$ into a mixture of rank-one amplitudes $R_{k,:}^\top (LA)_{k,:}$. Each gives a product of the received direction with R's reference. For product signs $a_i,b_j\in[-1,1]$ the CHSH combination is at most $|b_0+b_1|+|b_0-b_1|\le2$ in absolute value. Convex mixing preserves this bound.

After the sharp slot flag the entire relay factor has dimension one. In particular every admitted endpoint arrangement has exactly the same relay word and internal charges. Let $c_z$ be the amplitude of a local scale outcome followed by restoration to that word. This factor is independent of $k$ since the ends and the electric price are parked. The new amplitude is $c_z Y$. Squaring and summing also proves the corresponding probability product for coarse records and unread local controls. Thus the conditional distribution of scale readings on successful spin deliveries is exactly the same as on the separate accepted scale copies, with every measured position restored. The scale can be replaced without affecting the conditional spin distribution. This identifies a specific ambiguity even in a joint experiment. It does not exclude spin carried by a spatially distributed excitation.

## What if the four charge and load readings agree throughout?

Test only whether $Q=N$ at all four cuts, with a single pass bit and no position record. Insert that test at the $n-1$ internal boundaries of $n$ equal free intervals of total exposure $t$. There is no intervening scale in this comparison. Passing puts U and D in opposite endpoint groups. The final flag requires them to have exchanged groups.

Assign height 0 to R and its leaves, 1 through 9 to consecutive relay slots, and 10 to T and its leaves. The function
$$
 F=\ell_U-\ell_D-\mathbf{1}[\ell_U>\ell_D]
$$
moves by at most one per exchange, including when U and D swap with one another. It starts at $-10$ and must end at 9. Diagonal prices leave it fixed. Writing $P_+,P_-$ for the two allowed orientations, $P_+(H-12I)^kP_-=0$ through order 18. The [spectral bound](WEAK_POLARIZATION.md#reproduction-and-precision) gives $\|H-12I\|\le15$. Taylor's integral remainder, with the remaining exponential unitary, bounds each crossing block by $(15t/n)^{19}/19!$.

Replace each projected step in turn by its two diagonal blocks. Both steps are contractions, and the off-diagonal difference has norm at most the crossing bound by the same argument in both directions. The diagonal product cannot reverse the endpoints. Hence the probability **per prepared launch**, including all intermediate passes and the final reversal, is at most
$$
 \min\{1,[n(15t/n)^{19}/19!]^2\}.
$$
At $t=48$ and $n=512$ this is below $7.50\times10^{-24}$. Monitoring changes the experiment. This bound makes no assignment of an unobserved trajectory to the earlier releases.

## Reproduce the banks

Run `python -B -W error -m model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge.weak_midpoint` and repeat with `--park`. Seeds 79044661258115 and 79044661258116 use $2^{59}$ simulated prepared launches for each joint bank and $2^{51}$ for each separate scale setting. Keep missed slot flags, refused preparations, positions, terminal failures and all four sign pairs at each random setting. Conditional on $n$ arrivals the randomly signed CHSH score has range eight. Its radius is $8\sqrt{\log(8192/.01)/(2n)}$. With the [scale radii](WEAK_RELAY.md#which-impulse) the union bound gives simultaneous counting coverage above 99% per run for the calculated probabilities. The simulation adopts the [release precision and supplied detector assumptions](WEAK_POLARIZATION.md#reproduction-and-precision). The few arrivals per trillion and the need for coherent endpoint control limit this instrument.
