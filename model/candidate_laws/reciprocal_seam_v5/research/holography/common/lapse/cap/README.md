# Can a home read a modular redshift?

**2a · Clock measurement.** All 15 homes, separately, can distinguish and reconstruct any stationary reference on either equal-charge survey tree. Fourteen local probabilities suffice. On both trees a mixture of prepared local hits and free waits gives an exact modular return without an extra projection in its preparation. A change of phase lift is essential for this particular preparation class. The mixture and the lift are designed.

**2b · Comparing clocks.** For a common reference implementing the observed return, every home must assign a matched complete return the same modular duration. This excludes a relative change in that duration as the explanation of the area signal. The conversion of a modular duration to **proper** ticks at each home remains unknown. The same records allow the Tolman clock ratios of a static de Sitter patch, flat rates, or other positive rates.

[Local reader and preparation](probe.py) · [Receipt and simulated counts](result.json) · [Independent checks](test_probe.py) · [Area domains](../../contraction/README.md) · [Rim test](../../loggate/rim/README.md)

## What the homes compare

Use v5 [Level 202](../../../../../cloud/receipts/level202-r13952/manifest.json), job `20261216-v5-r13952-02`, shot 0, SHA-256 `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`. Add 1,597,150,000 to home numbers. The script verifies the central catalogue and the registered order and field table. Only field 340 comes from the archived occurrence. The [four field words](../../stationarity/ceiling.json) 347, 346, 341, 340 encode $(J,B)=(00,01,10,11)$ by $E_{11}=-3J$, $E_{15}=-4B$. The comparisons below are simulated follow-ups on the same two trees used by the exit survey, omitting either 0 and 3 or 0 and 6.

On new copies, use tag 2 amid 1 on the 15 sites. These singles carry equal charge. [The registered release](../../../../../SPEC.md#release-and-detection) preserves each electric field, whose energy only contributes a common phase. On tag positions each active edge therefore acts by the two by two matrix with diagonal $(1-i)/2$ and off-diagonal $(1+i)/2$. Write $U$ for their product in order. The native generator agrees up to a scalar on all eight tree and field combinations. The scalar cancellation applies to every field on these trees.

Home $s$ asks whether its tag is there, $P_s$, on its own last contact of a list. The remaining disjoint questions or operations away from $s$ commute with this detector. Count complete returns from that cut, with all intermediate contacts unobserved. This supplies a comparison of the same registered lists, without assigning elapsed time to order or inserting a universal time origin. A full list can contain different numbers of local comparisons for different homes.

**Control.** Charge contrast $-4$ launched at 1113 gives a different reading at 796. Select an arrival there after one return, then ask for a return in the next list without changing links. The native sector gives $0.250955\to0.253451$ on the first tree and $0.500954\to0.505937$ on the second when $J$ rises, for either $B$. The equal-charge clock gives $1/4$ and $1/2$ respectively with no change. The field intervention is visible to the other detector.

## Why a single home can check the common reference

Write $Uv_j=e^{i\phi_j}v_j$ with increasing principal arguments, indices 0 through 14. Set $W_{sj}=|v_j(s)|^2$. The [200-bit interval check](probe.py) separates the eigenvalues and proves all weights positive. A stationary reference has populations $r_j$. Only stationarity under the return is assumed for this inverse.

One terminal question without an intervention gives $(Wr)_s$ at every wait. The uniform mode $u$ is fixed and has every weight $1/15$. Consequently $X=|u\rangle\langle u|-I/15$ is invisible at all 15 sites. A certified minor gives rank 14, so this is precisely the missing direction among stationary references.

On a fresh copy ask the same home question once, **pool both answers**, continue for $n$ returns, then ask there again. The first comparison removes just the coherences between the site and its complement. For $b_s(n)=\sum_j W_{sj}e^{in\phi_j}$ the subsequent probability is
$$
p_s(n)=\sum_j D_{nj}r_j,\qquad
D_{nj}=W_{sj}\big[1+2|b_s(n)|^2-2\Re(\overline{b_s(n)}e^{in\phi_j})\big].
$$
This follows by applying $P_s\rho P_s+(I-P_s)\rho(I-P_s)$ before the free return. For both trees at each site the matrix of the normalization row and $n=0,\ldots,13$ is invertible. Fourteen probabilities are necessary for arbitrary normalized stationary references if each setting yields one linear mean, by dimension. For a joint comparison across all homes, a **single** extra setting suffices beyond the unmarked frequencies. At 790, for example, $b_s(1)=-i/2$ and the change at one return per unit $X$ is $2(|b|^2-\Re b)/15=1/30$.

The time translates of a home question also generate the full matrix algebra in this fixed sector. The first 15 translated vectors form a basis by the Vandermonde determinant. Adjacent overlaps are nonzero since the one-list return amplitude is $[(1-i)/2]^{\deg s}$ on the tree. Products along consecutive vectors therefore give every outer product of the basis up to a nonzero factor. This algebra statement does not assume the availability of arbitrary gates.

## A clock from hits and free waits

Use [finite modular action](../../../../../../../../paper/executable_observer_construction.tex#L1552) on effects. To carry the full history forward one list, a faithful reference must obey
$$
\rho^{iT}=c U^\dagger,\qquad |c|=1.
$$
It follows that $\rho$ is stationary. **At most one** real duration $T$ implements this for any such reference. Otherwise its log gaps are all integer multiples of a common frequency, and the phase gaps of $U$ are commensurable. The uniform eigenvalue 1 and $\det U=(-i)^{14}=-1$ would then make all eigenvalues roots of unity. But $|\operatorname{Tr}U|^2=|(7-27i)/4|^2=389/8$ is a rational noninteger. See the [frequency proof](../../calibration/README.md#why-a-perfect-compensated-colour-reading-could-determine-an-arbitrary-time). Each home tests the same full matrix algebra, so a simultaneous implementation on a common reference forces this same $T$ for all homes.

A sharp hit at home $s$ prepares modal probabilities $W_{sj}$. Free waiting cannot change those probabilities. Any mixture of such preparations fixes the uniform-mode population to $1/15$. This excludes **every positive principal duration** for this class. The principal phases sum to $-5\pi$ by determinant and interval bounds, so $\sum_j\exp(-\phi_j/T)>15$ by convexity, whereas the uniform phase is zero.

### A stricter exclusion on the tree omitting 0 and 6

The two modes $\lambda_\pm=(\pm\sqrt7-3i)/4$ have equal weights $1/21$ at
$$
787,\ 796,\ 1106,\ 1107,\ 1112,\ 1113,\ 1114,\ 1117,\ 1118.
$$
This includes observer 0, centre 1113, exterior reporter 796 at link 11 and both reporters at 15. To check exactly, let $P$ project onto the kernel of $(U-U^\dagger)/(2i)+3I/4$. Gaussian rational elimination gives complex rank two for $P$, and $D=(U+3iI/4)P$ is Hermitian with $D^2=7P/16$ and trace zero. The mode projectors are $P/2\pm 2D/\sqrt7$. The receipt gives both diagonals of $P,D$. At the nine sites these are $2/21,0$.

Any mixture confined to these hits followed only by free waits gives the same population to the two modes. No duration and **no choice of lift** can implement a modular return there. Implementation implies stationarity, and then the two equal populations cannot rotate their mutual coherence by the required different phases. This is a restriction on preparing the reference. Those same nine observers can read a reference prepared on the larger panel.

### A constructive choice on the full panel

Change phase 8 by $4\pi$ and one further phase by $2\pi$, index 11 on the first tree, 7 on the second. Call these chosen lifts $a_j$. The uniform mode is index 13. The hit constraint fixes the positive root
$$
 \sum_j e^{-a_j t}=15,\qquad T=1/t,\qquad r_j=e^{-a_jt}/15.
$$
It is unique since the sum starts at 15 with negative derivative, is strictly convex and diverges. Interval bisection followed by inversion of the minor excluding site 1105 and the last mode gives

| Omitted | Modular duration | Smallest of 14 positive mixing probabilities | Maximum extra free waits |
|---|---:|---:|---:|
| 0, 3 | 32.26025736 | 0.009856 | 588 |
| 0, 6 | 30.62850488 | 0.009112 | 583 |

The uniform-mode equation fixes the probability sum, hence the omitted last equation follows. Use the listed hit mixture, five common free returns and the [finite random waits](../../calibration/README.md#a-reference-made-from-local-records) which erase each nonzero phase gap in the pooled ensemble. A sharp tag prepared at the chosen home suffices. No intermediate projection is used for this preparation. The lifts were selected for feasibility after exploring alternatives. The clock duration follows from that choice. No law selects it, and these are different prepared trees.

## Local forecasts and a control hidden to all unmarked homes

Include principal references $r_j\propto e^{-\phi_j/T}$ at $T=64,128$ using the extra preparation operation of an unread question at 1115 after five free returns on selected copies. Also use the $64$ reference plus $(r_0-r_{13})X$, which makes modes 0 and 13 equally populated. This last mixture passes every unmarked comparison and cannot implement a modular return at any duration. All three additional references have certified positive mixing weights. At 790, 1114 and 1118 the first marked return separates the degenerate control from $64$ by more than 0.00010 on either tree.

[Simulated counts](result.json) on field 340 give each home only its own training probabilities at $n=0,\ldots,63$ for each of the four preparations. The left inverse of the augmented matrix has maximum absolute row sum below 700 on noisy columns. Propagation of these estimates to held $n=89,101$ has row sums below 6. The held counts and all **180** forecasts agree to within $2.64\,10^{-8}$. The worst inferred population error is below $2.07\,10^{-6}$. These are follow-up calculations, with no claim of collecting such trial counts in the archive.

The 7,920 binomial proportions have $2^{50}$ trials apiece. The numerical means agree with the interval formulas within $10^{-11}$. Hoeffding and a union bound give simultaneous error $1.2\,10^{-7}$ at failure probability below $1.32\,10^{-10}$ conditional on the sampler and apparatus. This permits population error $8.4\,10^{-5}$ and held discrepancy $8.4\,10^{-7}$. For the three working preparations the endpoint modes keep their principal phases. Using only the two recovered populations in $T=(\phi_{14}-\phi_0)/\log(r_0/r_{14})$ gives disjoint conservative ranges on each tree. The hit-only estimates lie between 30.21 and 31.06 on the second tree, 31.79 and 32.74 on the first. The selected lifts and exact preparation proof are required for interpreting a clock action. Two probabilities alone would not verify it.

## The missing de Sitter comparison

The effective algebra of these history questions is the same full matrix algebra at both homes. It supplies no strictly nested geometric caps on this sector. The [conditional cap modular theorem](../../../../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L4920) requires support-visible cap flow, compatible refinements, cross-ratio rigidity and an independent geometric KMS calibration. The [finite split](../../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/FiniteCapGeneratorSplit.lean#L43) explicitly supplies a boost. Neither identifies an observer’s proper-time conversion here.

Write $b_s>0$ for proper ticks per modular unit at home $s$. Even perfect measurements of the above clock fix only the common modular interval. Rescaling each $b_s$ and inversely rescaling its local angular frequencies keeps every phase and tag comparison fixed. On a stationary geometry identifying the same two modes in two independently calibrated proper clocks would give $b_s/b_c=\omega_c/\omega_s$ from the matched log gap. In a static de Sitter patch of curvature radius $R$ the prediction at centre radar distance $L$ is $b_s/b_c=\operatorname{sech}(L/R)$, since $L=R\operatorname{artanh}(r/R)$ and the lapse is $\sqrt{1-r^2/R^2}$. A common conversion would give unity, excluding that off-centre prediction for finite $R$ and $L>0$. The common conversion is a separate assumption. Counting contact layers does not establish a universal proper exchange rate. No home sits in the [unobserved rim gaps](../../loggate/rim/README.md). The colour clock supplies no field-dependent area slope there.

## Replay from RER

~~~sh
m=model.candidate_laws.reciprocal_seam_v5.research.holography.common.lapse.cap
d=model/candidate_laws/reciprocal_seam_v5/research/holography/common/lapse/cap
.venv/bin/python -B -Werror -m "$m.probe"
.venv/bin/python -B -m pytest -q -W error -o consider_namespace_packages=true -p no:cacheprovider "$d"
~~~
