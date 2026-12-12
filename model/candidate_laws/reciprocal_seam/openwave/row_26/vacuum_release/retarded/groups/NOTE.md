# Weigh every member and let every member move

**The four-member centre responds inward at all 28 simulated releases. Changing only how the receiver was prepared reverses all 28 responses at unchanged inertia.** This gives a way to separate this signal from any additional response common to the two preparations.

**Change the source alone.** Two [centred sources](MATCHED.md) agree on inertia, total opening work, inventory and symmetry. At 64 pitches the inward slope differs by about 50%. A [single source impulse](impulse/NOTE.md) also gives the inverse-square term after summing over lags. At individual lags its sign can reverse.

Imagine four people on separate patches who can each tell you where one mark landed. A small kick tests how readily each mark moves. Share the kick so that all four start moving at the same speed, then use those same shares to average their displacements. This gives a way to weigh and track the whole group without choosing a favourite mark. At release every member can move, including the three that balance the fourth's charge.

A kick compares neighbouring possible starts. A landing can also receive contributions from two starts **two steps apart**. Those alternatives can reinforce or cancel even when every kick reading agrees. Here they account for the entire change in initial acceleration induced by the source. This is a prediction about the released centre in the specified apparatus. There is no measurement of a persistent bound body.

[Plan](DESIGN.md) · [Isolated calibration and proof](SCANS.md) · [Recorded means](records.json) · [Propagation and release](release.py) · [Independent checks](test_groups.py) · [Angular bounds in Lean](Bounds.lean)

## A prediction made before reading the landings

Call the source centre A and the receiver centre B. Each station is a group of six-owner rings. Prepare one lower at the centre ring and one colour at each of the three outer rings, in an upper-single background. Each position alternative has its own minimum electric field and the common c5 transverse reference. Mixing the two senses of unit winding on each ring independently gives zero mean current. Recoil and the two energy scans use isolated copies. In chart pitches, unit-gap release exposures and phase radians they give

$$
 M=48.36579762,\quad A_s=5.89539935,\quad B_p=1.43731339.
$$

Here $M$ is the response to a translation impulse expressed as an inertia. The other two numbers measure how the work and the probability at a uniform port respond to a flux phase. They have separate [local counters](scans.json). No positions at the far station enter those three inferences.

The source holders turn up every incident exchange together, including links outward from their rings. The field propagates on the [same smooth start and plateau](../ASYMPTOTIC.md#one-schedule-for-every-receiver) for all receivers. The rate parameter $\epsilon$ is the plateau exposure **per contact per paired field comparison**. At B, stop each member using only the measured current and its kick response. Then open all its contacts simultaneously with no further control during this release. A dot denotes a derivative in the release hand while the field step is parked. At initial release, $X$ is the inertia-weighted mean of all four positions. For separation $RN$, with $N$ directed from A to B, the predicted slope with $n$ source copies is

$$
 -N\cdot\left.\frac{d\ddot X}{d\epsilon}\right|_0 =
 \frac{n}{R^2}\frac{\pi K^2 A_s B_p}{128c} + o(R^{-2})
 = \frac{n}{R^2}(2.21260036\times10^{-6}) + o(R^{-2}).
$$

This is the difference against the **same parked source at zero rate**, per change of rate. It does not assert that the total acceleration with the source present has this value. The ratio of the coefficient to $nM$ is $4.57472112\times10^{-8}$ for any fixed numbers of identical source and receiver copies. The [derivation](SCANS.md#why-the-angular-sums-apply) fixes its sign and normalization, including the cancellation of the leading mixed electric term under inversion of the source offsets. The source multiplicity is held fixed as the range increases. The field preparation, chart and calendar are supplied. No $G$ was used or fitted.

## What happened on the regular chart

Use sources centred at A, or at A plus and minus six pitches along the first axis. Keep the four stocks in **each** copy and the same rate at each contact. The table shows axial inward slopes in $10^{-9}$ units. The last column divides the single-source slope by its leading prediction.

| Receiver comparison | Range | One | Two | Two / one | One / leading |
|---:|---:|---:|---:|---:|---:|
| 334 | 32 | 2.43963 | 5.83744 | 2.393 | 1.1291 |
| 334 | 48 | 0.98643 | 2.08338 | 2.112 | 1.0272 |
| 334 | 64 | 0.54500 | 1.12093 | 2.057 | 1.0089 |
| 392 | 32 | 2.62283 | 6.53260 | 2.491 | 1.2139 |
| 392 | 48 | 1.00215 | 2.12661 | 2.122 | 1.0435 |
| 392 | 64 | 0.54783 | 1.12748 | 2.058 | 1.0142 |

The [complete record](records.json) includes 40 and 56 and two oblique placements. At 32 pitches the leading estimate misses by up to **51.2%** of the prediction for the doubled source. At 64 it misses by at most 4.4%. Summing the leading terms at the actual ring separations instead of the group centres reduces the largest discrepancies to 33.6% and 1.3% respectively. The analytic result is a large-distance limit. No finite-radius correction was fitted. Changing the covariance extrapolation changes the first 14 slopes by less than 0.060%. This comparison tests sensitivity to the period choice and supplies no bound on all numerical errors. The numbers are simulated means without trial noise.

## Which comparison could isolate an extra pull?

On receiver copies choose winding zero with probability $2/3$ and each of the two second windings with probability $1/6$. Keep every other setting. The nearest correlation is still $1/2$. The correlation across a corner changes from $-1/2$ to $+1/2$. Every one-hop work curve, including every rest setting and its derivative, is unchanged. Every term in the source-dependent landing slope changes sign. Averaging the two banks gives **zero**. A common additive slope $g$ would survive this average if the other contributions are odd under the switch. A [detector control](test_groups.py) adding either sign of a common $10^{-12}$ slope to the endpoint weights recovers the inserted value within $5\times10^{-22}$ in arithmetic on simulated means. This tests the estimator only. An unresolved common term under different release dynamics remains possible.

More generally let $x,y,z,w$ be the total probabilities of absolute winding $0,1,2,3$, with both senses balanced. The two real correlations are
$$
 h=x+(y-z)/2-w,\qquad b=x-(y+z)/2+w .
$$
At $h=1/2$, **every** $-1/2\le b\le1$ occurs. One choice is $x=(1+2b)/4$, $y=2(1-b)/3$, $z=0$, $w=(1+2b)/12$. Thus identical kick curves admit every slope from minus twice the listed inward slope through the listed positive slope. An additional independent comparison can select the positive endpoint. If the antipodal correlation $x-y+z-w$ equals $-1$ then only the first harmonics remain at this recoil. With $h\ge1/2-e$ and antipodal correlation at most $-1+f$ one obtains $b\le-1/2+e+f$. [Lean](Bounds.lean) verifies these statements and the half-sum test. They describe what would distinguish a restricted excitation. The law has yet to select this sector as ordinary freely moving matter.

## Phase and landing audit

1. **Calibrate in isolation.** The minimum electric cost per field comparison is $V=Q^\top GQ/108$ for the owner inverse Laplacian $G$. On separate copies place the other members sharply and vary one between adjacent positions. The two quadratures of the odd reading give the phase difference as in the [one-member test](../RECOIL.md#what-the-six-owners-measure). From the all-zero reference, single and double changes suffice because $V$ has only pair terms and one-site terms. For $k$ changed positions add the costs of their pairs relative to the reference and subtract $k-2$ times the single changes. This uses 170 adjacent differences on four rings and 740 on eight. The calculation checks all 1,125 remaining four-ring words and 7,261 held eight-ring cases to within $1.1\times10^{-15}$ radians per comparison. These checks use ideal quadratures generated from the minimum cost. They validate the interpolation, without testing control hardware.
2. **Hold the isolated phase.** Apply the compensating diagonal $e^{iV}$ at the source per field comparison and prephase the probe by $e^{iTV}$ for its known wait. These are commissioned **pair-controlled** phases. No position is measured during a coherent trial. A fixed diagonal extension outside the opening support suffices at first order because an exit has no terminal overlap. The joint energy between stations is left intact.
3. **Sum the incoming signs.** For a source edge and probe chord let $X_{\sigma\tau}$ be their four cross energies, with the first endpoint labelled positive in the code. Set $\alpha=s\sum_{\sigma,\tau}\sigma X_{\sigma\tau}/2$ and $\beta=T\sum_{\sigma,\tau}\tau X_{\sigma\tau}/2$. At fixed active endpoints, $\alpha$ depends on the other receiver positions only and $\beta$ on the other source positions only. Each conditional exponential therefore factors into an active-pair phase and one mean per spectator. At zero drive average the probe phase over **all** source positions. For a drive insertion use the conditional averages in the [signed response](../probes/NOTE.md#change-only-which-member-can-move) with the actual signed product of the charges. The [tests](test_groups.py) enumerate the spectator phases and both signs at both endpoints, including the quadrature used for stopping.
4. **Count the landings.** At the parked field step, dressed shifts at disjoint contacts commute. Distinct rings have no common two-hop neighbourhood, so cross terms in the initial acceleration commutator vanish. The position mean uses all endpoints. Returns cancel by the local vector sum of the three outward links. The only interfering two-hop terms within one opening join starts on either side of a corner. With complex chord visibility $Z_j$, unadjusted rate derivative $Z'_j$, stop kick $k$, derivative $k'$ and chord $d_j$, use $u_j=\operatorname{Re}[(Z'_j+iZ_j k'\cdot d_j)e^{ik\cdot d_j}]$. The change in landing weight is $(2u_j-u_{j-1}-u_{j+1})/12$. Its sum is zero. Projecting onto the six owner positions gives the reported acceleration derivative. These are signed derivatives of means, never individual probabilities.
5. **Keep the limits separate.** The derivative is taken at zero drive first. The [finite sphere bounds](../ASYMPTOTIC.md#6-a-finite-sphere-sequence) carry over for a fixed number of bounded groups, as do the [local rest bounds](../RECOIL.md#why-a-small-rest-setting-exists) with positive initial mobility $hF_1/6$ and a finite multiplier on the source generator norm for the number of contacts. The error in a finite difference scales as $O((T+1)^2|\epsilon|)$ on this branch. A rate $o(R^{-4})$ suffices to retain the leading limit. This gives no fixed-rate late-time force. The analytical propagation limit is separate from the Lean proofs of the finite identities.

## What this discharges

The same prepared inventory now supplies a positive translation inertia and an unfitted signed response with the required distance power. The two measurements do not yet establish that inertial mass sources ordinary gravity. The measured angular preparation can reverse this entire response, and its coefficient is per imposed exchange rate. A derivation on independently identified matter must explain the common part of the range acceleration or establish it by a different implication, such as [two surveys with the same clock standard](../../../operational_coarea/rotating_rim/return_area/lapse/NOTE.md). No microscopic detection of a minute gravitational displacement is required by that route.

Run from RER with NumPy, SciPy and the Lean project available.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.groups
d=model/candidate_laws/reciprocal_seam/openwave/row_26/vacuum_release/retarded/groups
python -B -m "$m.scans" --verify
python -B -m "$m.release" --verify
python -B -m pytest -q -p no:cacheprovider -W error "$d"
f="$PWD/$d/Bounds.lean"
(cd Lean && lake env lean -j2 -DwarningAsError=true "$f")
~~~
