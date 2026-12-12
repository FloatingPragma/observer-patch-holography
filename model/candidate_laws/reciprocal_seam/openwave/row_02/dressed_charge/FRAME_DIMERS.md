# Can the same charge move while carrying a frame?

**A single lower can move within each of 30 pairs without changing its selected frame.** On reopening the full path every input in the selected space loses at least 0.01489 of its frame probability in one comparison. Two frame orientations also give different charge displacements. The bearings here are assigned to actual positions of the moving stock. Their interpretation as spatial orientations is an apparatus choice.

[Physical routes and release](frame_dimers.py) · [Turn and selector](frame_turns.py) · [Independent checks](test_frame_dimers.py)

## How the positions carry the bearing

Use the [vacancy guide prepared from zero field](NATIVE_ARM.md) on replicas of `20261203-electric-seams-v1`, Level 4, seed 2026120113. The Level 4 manifest SHA-256 is `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. The journal identifies the strict entrance at 2661 and 2663. Keep either collar, measure the launch assignment and correct the lower to site zero. The [66 owners](ALTERNATING_SOURCE.md) number their sites from zero. On 2661's continuing clock each matched comparison supplies one field step or a simultaneous release exposure $1/3$. The shutters, branches, stores, pulses and counters are supplied. The following readings are calculations.

Assign bearing $x$ to sites $2+2x,3+2x$ for $0\le x<30$, in the [turn table](frame_turns.py) order. Use $e,o$ for the two members. One occupied site fixes all labels and electric readings. The other mobile sites are vacant. No separate register retaining a bearing is needed. The replay starts on the actual source tree, checks each dressed hop and its inverse, and obtains sums of squared link readings 238 and 235 on $e$ and $o$.

A bearing permutation must transport both alternatives of the charge. Sort the destination indices by 30 alternating layers of parallel adjacent comparisons, starting on even slots. The swaps are determined by the requested permutation. No read of the occupied slot enters the schedule. At each inversion number the four consecutive sites locally from 0 to 3. Use these six steps, each followed by a free field step.

| Step | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---|---|---|---|---|---|
| Crossing | hold | 01 and 23 | 12 | 01 and 23 | 12 | 01 and 23 |
| Each idle pair | swap | swap | swap | swap | swap | swap |

The four destinations are $2,3,0,1$. Every alternative spends three steps on each parity. All 120 turns including the identity use 180 routing steps with integrated squared reading 42570. Thus the routing phase $\exp(-i42570/108)$ is common. The residual chart on each bearing acts on both members equally and uses its own balanced steps. This transport depends on the vacancy background. An upper occupying an unused slot also experiences the weak chart.

## Measuring motion without opening the pairs

Let $P$ denote the selected rank-two projector on the 30 positions. Feed site $2+2x$ by sharp exchanges and apply the selector. Its unnormalized map is $-\sqrt5 P/7$, so the retained bearing vector is $\phi=\sqrt{15}\,P|x\rangle$ up to phase, with success $1/147$. Prepare the same orbital $(1,i)/\sqrt2$ on every pair. One implementation applies phase $+i$ to the odd exchange component and then a full swap. Each pulse is followed by a field step. The two alternatives pay one exposure at each parity.

Keep the branches and all contacts between pairs parked. Open the 30 internal exchanges at unit gain with c4 active. On each pair, apart from a common scalar, the generator is
$$
H_{\rm pair}=M Z-X/2,\qquad M=(238-235)/72=1/24
$$
with $X,Z$ Pauli matrices. The selected frame factors out exactly. The energy relative to the pair midpoint is $\pm R$ with $R=\sqrt{M^2+1/4}$. The pair measures the same electric detuning as the full guide. It has a different stationary spectrum. Its mean displacement after $t=1/3$ is $\sin(2Rt)/(4R)=0.16357615$ pitches for every selected orientation.

## Reopening the entire guide

Activate all 65 bonds at the same gain. Let $S=\sum_{x=0}^{28}|x\rangle\langle x+1|$ and $D=PSP$. Compression to the selected space adds half the identity and
$$
-\tfrac12\big(D\otimes |o\rangle\langle e|+D^\dagger\otimes |e\rangle\langle o|\big).
$$
For an input $\phi\otimes(a,b)$ the initial rightward current summed over the cuts becomes $\Im(\bar a b+\bar b a\langle\phi,D\phi\rangle)$. All orbital quadratures could be independent of orientation only for scalar $D$ on the selected space.

| Starting column | Initial current | Mean displacement | Probability outside the 60 sites | Total frame loss |
|---:|---:|---:|---:|---:|
| 4 | 0.52893447 | 0.17664134 | 0.00154137 | 0.02662144 |
| 16 | 0.62650283 | 0.20920957 | 0.00029085 | 0.02482574 |

For displacement use fresh input and output copies and difference the mean position over all 66 sites. Summing right-bank changes gives the same reading. The tests independently integrate the bond currents. For frame return keep the 60-site subspace coherently and apply the selector accepting either parity. Score every tail result and failed selection as zero. The raw success rate equals $5/49$ times the retained frame probability. For example, with $2^{28}$ successfully prepared inputs per setting a simultaneous 99% Hoeffding allowance for four position means and two raw return rates is $\sqrt{\log(1200)/(2\cdot2^{28})}$ times the score range, 65 or 1. This separates the two displacement readings and both return rates from the closed prediction. Initial preparation failures count separately.

## Why frame loss is unavoidable here

For the fixed slot order and chart section, $\|D\|^2\le\|D\|_F^2=(91+9\sqrt5)/900$. To check the value let $A$ be the sum of the twelve selected turn matrices. The [selector](frame_turns.py) gives $1800P=B+\sqrt5 C$ with Gaussian integer matrices
$$
B=(A+3I)(A-2I)(5A+60I),\qquad C=-(A+3I)(A-2I)(3A+24I).
$$
The replay sums $\operatorname{tr}(PS^\dagger PS)$ and gets numerator $327600+32400\sqrt5$ over $1800^2$.

Use the interaction picture of the entire diagonal. It preserves the frame projector $P\otimes I$ extended by zero to the six tails. The hopping norm is at most one. Every active site has precisely one link to another pair or a tail, in addition to its own pair. The former links constitute a matching. The internal hops preserve the frame. The matching moves an input isometrically before the factor $1/2$, and the part that projects back has norm at most $\|D\|$. All one-hop destinations from the active sites avoid the two ends of the path. The integrated parity phases give the same magnitude on both directions. Thus the first-order rejected amplitude has norm at least
$$
\frac{t}{2}\frac{\sin(Mt)}{Mt}\sqrt{1-\|D\|_F^2}.
$$
At second order the paths returning to their starting site are identical on each parity and lie in the accepted space. The two translations by two sites have norm at most $1/4$ each before integration. Together they cost at most $t^2/4$ in the bound. The unitary integral remainder costs at most $t^3/6$. Subtract both corrections at $t=1/3$, use $\sin u/u\ge 1-u^2/6$ and square. The loss exceeds 0.01489 for every selected input including correlations with parity. An additional cost of eight per unlike load on active path links only changes the common interior energy and the end diagonals. The proof and tests cover that control too.

The full open matrix also has simple spectrum. Nonzero neighbouring entries fix every component of an eigenvector once the first is known. A two-dimensional irreducible frame cannot be preserved by this release as an exact symmetry at all times. The ordered-slot bound tests a specific realization. It does not exclude other charge supports or establish a spatial spin assignment for the original moving line.

~~~sh
pkg=model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge
python -B -O -W error -m "$pkg.frame_dimers"
python -B -m pytest -q model/candidate_laws/reciprocal_seam/openwave/row_02/dressed_charge/test_frame_dimers.py
~~~
