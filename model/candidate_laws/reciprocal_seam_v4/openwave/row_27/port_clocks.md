# A five-station electrical timing test

**All ten links keep the same first return when either end changes which two ports it uses.** A single port can miss that front. Timing the second reflection and one triangular return fixes the relative clocks and delays on the specified apparatus. The inferred legs fail a flat three-dimensional distance test. A curved example fits, so this result alone cannot identify the physical geometry.

[Registration and exact readings](port_clocks.json) · [Calculation](port_clocks.py) · [Signed return tests](test_port_clocks.py) · [Earlier three clocks](aperture_clock.md) · [Turn and sender delays](aperture_delay.md)

## 2a · What the stations compare

The numbered sites below are local to this table. Use the [Level 202 fork](fork_light.md) registration, release `20261203-electric-seams-v1`, run `level202-r3000`, seed 2026120202, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. The receipt adds 159 local records to those in the fork and three-clock experiments. The station selection used the chart to find disjoint supports and clear fronts. The pulse readings are simulated follow-ups.

| Site | Holder | First two ports | Third port |
|---|---:|---:|---:|
| 0 (K) | 1549354419 | 3, 10 | 1 |
| 1 | 1549354399 | 1, 3 | 10 |
| 2 | 1549365869 | 1, 10 | 3 |
| 3 | 1549365881 | 3, 10 | 1 |
| 4 | 1549365839 | 0, 8 | 2 |

Keep matter fixed. At its own launch mark a sender adds ±ε times its signed port vector to face flux, reads its own oriented electric difference at successive continuing writes, and differences launch means divided by 2ε. The supplied schedule gives one field step per write. A supplied mirror at port v adds ±v(vᵀq) to flux after each step, with fixed sign per trial and potential q. It can supply work. Use fresh trials and retain all records. Take the odd half-difference between mirror signs and the even half-sum minus mirror off.

| Links in either direction | First odd | First even |
|---|---:|---:|
| 01, 12, 23, 34, 40 | 4 | 5 |
| 02, 13, 24, 30, 41 | 6 | 7 |

All four combinations of the first two ports agree. At site 1 on port 1 with mirrors at 2 on port 1 and 3 on port 3, average over their independent signs weighted by the sign product. The first mixed response is **1/1062882 at seven**. The direct replay changes the launch origin by three writes between signs. Stationarity of the free step and subtraction on each local clock preserve the contrast.

## 1 · Why changing apertures can work

The five triples of incident faces are pairwise disjoint. **Within** one triple each port uses two faces, and the three signed vectors sum to zero. Any two span the same plane. With L the seam incidence Gram, D the diagonal inverse face areas divided by three and T=2I−DL/3, the free flux-to-potential kernels start with D, TD and continue by the recurrence Kₙ₊₁=TKₙ−Kₙ₋₁. They are symmetric. Through four writes every contributing path has at most three seam crossings, so its intermediate faces are adjacent to at least one endpoint. The chart closes all those neighbours.

Let k be a signed first transfer at d writes between matched launch and read ports. The odd echo starts at 2d with k². The even echo starts at 2d+1 with k²vᵀDv. The mixed contrast starts with twice the product of the three legs, one path per order. This only uses first transfers. The full replay checks the cancellations with feedback enabled.

The first two-port block has rank two on eight links, rank one on 12 and 13. At site 1 port 10, the leading contributions to sites 2 and 3 cancel. Against their first ports the next transfers are 5/1458 at three and 239/419904 at four. Each single-port return is **two writes later**. Even a disjoint electric port can mislead.

Instead take the earliest resolved echo over all four port combinations. Changing either basis multiplies the first block by invertible matrices. Some entry stays nonzero, and the sum of odd leading coefficients is a sum of squares for matched transmit and read ports. No single port guarantees this for rank-one fronts. At the listed settings, for each ordered link and any two actual ports at each end, some combination has odd and even leading coefficients above 10⁻⁷. Absolute error at most 5×10⁻⁸ per normalized contrast distinguishes that front from earlier zeros, also resolving the mixed and delayed controls. This is a resolution target. Arbitrarily weak gains or nearly parallel apertures have no such uniform guarantee.

## 2b · Clock comparison and distance control

Assume stationary reciprocal additive leg times dᵢⱼ, local write durations cᵢ, constant extra launch/read delay bᵢ per sender, fixed wait wⱼ per turn, and a calibrated one-write local self response at each mirror. No simultaneous clocks are needed. For the odd and even onsets tᵢⱼ and vᵢⱼ,

    cᵢ tᵢⱼ = 2dᵢⱼ + bᵢ + wⱼ
    cᵢ(vᵢⱼ − tᵢⱼ) = cⱼ + wⱼ.

All gaps are one. Comparing two senders on any common mirror fixes all c equal and hence all w zero. Reciprocity fixes a common b. In K units the 123 mixed onset is half the sum of the three odd times minus b/2. Seven forces b=0. The legs are 2 and 3. This uses exact write onsets. With onset errors ≤δ<1/2 the pairwise rate ratios from a common mirror are between (1−2δ)/(1+2δ) and its reciprocal.

If the legs are geodesic lengths in common units on a static Euclidean rest slice, centre the matrix of squared lengths and multiply by −1/2. The four nonconstant Fourier modes have eigenvalues −4 cos(2πj/5)−9 cos(4πj/5), j=1…4, all above .45. This needs **four** Euclidean dimensions from any origin. Independent absolute errors ≤.03 per calibrated leg perturb that centred matrix by at most 2(6×.03+.03²) in operator norm by the row sums. The rank obstruction survives. This bound presumes the length calibration.

A uniform subtraction s from both lengths cannot give exactly rank three since each Fourier eigenvalue occurs twice. Taking s=(3−√5)/2 gives the diagonal-to-side ratio of a planar regular pentagon. Matching the times then requires b=w=s and a local self delay 1−s. The calibrated one-write response excludes that timing assignment. Without that identification the returns alone would allow it.

For a round three-sphere of inverse radius z the unit-vector Gram instead has first row (1, cos 2z, cos 3z, cos 3z, cos 2z). Its row sum changes sign between .73 and .74 while both nonconstant eigenvalue pairs stay positive. At a root the rank is four, giving five unit vectors in four dimensions and the prescribed shorter arcs on the sphere. This illustrates compatibility only. Neither physical radar speed, a proper clock, a bearing nor a change under a gravitating source follows from the held field experiment.

From RER, append `--mounted` to the first command for the archived registration.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -m "$m.port_clocks"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_port_clocks"
~~~
