# Can two receivers place two moving charges in one space?

**Yes for two separately launched charges on six stations in the stated experiment.** P and W each read a route out of the plane through its first three sites. They use a turn during delivery to place a second, planar route relative to the first. Four separate range measurements test this placement. Flipping the relative side preserves all eleven distances within the two routes. Two of the four new ranges exclude that flip.

[Propositions N.102–103](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf#page=295) · [Finite identities](JointPassage.lean) · [Independent checks](test_joint_passage.py) · [Holographic reconstruction](RECONSTRUCTION.md)

**2a · What the field records.** The charge and field evolve together. Two measured electric phases per home pick out when three moving contacts were visited among five possible groupings. A signed colour test on the successful arrivals distinguishes crossings from waits. The two longer routes are reserved for prediction. This uses the [split action](../../openwave/joint_field/ACTION.md) as an explicit extension. The individual rules for free motion and the field leave the coupling choice open.

**2b · What the two observers agree on.** P and W compare the same terminal and two spectral signs. They recover two histories, the same spatial ranges and the side of a plane up to their local handedness. Each uses its own modular time intervals. Matching writes, the first clock branch, balancing stocks, a unit link, the signed turn convention and the ability to make and deliver the comparisons are supplied. Positions and velocities refer to matched endpoints of intervals conditional on the terminal, with no path assigned inside an interval. A light calibration on these stations, access to the full angular field in one observer history and a response of the metric to matter require further records. There is no substrate persistence claim here.

## Which observations enter?

Use release **20261203-electric-seams-v1**, Level 202, level202-r3000, seed 2026120202. Manifest SHA-256 **4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47**. Rebuilding [the six rings](phase_chart.json) from the archive gives SHA-256 1915765265cbfa72a7f72335c40ed8d6e82d2fa953276f256d2bf4e62d9a2310. The archive supplies live contacts, faces and their order. All preparations, clocks and readouts below are simulated follow-ups. The nine holders and the agreed event names are those of [the home surveys](echo_atlas.md). The source and launch here are separate from the [r13952 catalogue comparison](sky_modes.md).

P (1549354416) reads PW at port 8. W (1549354392) reads WY at port 3. Use the eight edges through X. One mobile positive colour starts at P or V. It balances a lower through H with two held positives. The clocks use 1549354378–1549354425 and 1549365877–1549365879. Each has one positive charge beside a vacancy and its own balanced guard. Each pair has both oriented darts on the same traced face, so the corresponding row of the curl vanishes. An edge missing from a crop would be insufficient. The clock routine can therefore be run separately on copies without dropping a field coupling to these two links.

[Clock and pulse counts](joint_bench.json) · [Reader](joint_plan.py) · [Frozen predictions](joint_plan.json) · [Field and terminal counts](joint_passage.json) · [Colour and field counts](joint_turns.json) · [Inference](joint_score.py) · [Result](joint_score.json)

## How are five intervals identified?

One continuing write of each clock is matched to each group of disjoint releases. P takes a split, n passive waits, a relative quarter-turn scan and recombination. From the four joint return frequencies use \(Z=(p_0-p_2+i(p_3-p_1))/4\). Compare the measured advance from zero with n times the advance on one wait. W reads the active crossing frequency against a table of one through eight visits. Only five fits either readout. In contrast W cannot separate four and eight at this precision. The [control](test_joint_passage.py) requires the reader to report that ambiguity.

Use the coherent two-position algebra. Dephasing an equal mixture with zero or one split in the position basis gives polarization \(r=1-p_1\). The passive modular interval is \(|\arg(Z_1/Z_0)|/(2\operatorname{atanh}r)\). On the active bridge \(p_j=(g/\omega)^2\sin^2(j\omega)\), so \(\cos(2\omega)=p_2/(2p_1)-1\). Take the first branch. Dephasing the cheaper end along the rotation axis gives polarization \(\sqrt{1-(g/\omega)^2}\) in magnitude. Its modular interval is \(\omega/\operatorname{atanh}\sqrt{1-(g/\omega)^2}\). The branch and references matter.

| Clock | Local modular duration per matched write | Speed during a moving interval, steps per local modular unit |
| --- | ---: | ---: |
| P, passive | [0.0084267, 0.0084294] | [118.633, 118.670] |
| W, active | [132.7660, 133.7252] | [0.0074780, 0.0075321] |

The ratio of W's duration to P's lies between 15750.47 and 15869.14. Reflect the last spatial component and divide P's velocity by that ratio to obtain W's. Each wait has zero net displacement. Only matched clock intervals have this conversion.

## Field prediction before reading the schedule

The order observed at shared endpoints forces PK, PV, PW, WZ, WY successively in five groups. The [earlier surveys](echo_path.json) and [name correspondence](echo_checks.json) leave five choices for VX, XT, VH. For each release measure the commuting electric signs at both homes and then query the terminal by booked full deliveries to P and on to W. A miss stays in the table. For each successful terminal and each electric setting record ++, +−, −+, −−. The arguments of the two complex marginals with cosine and sine settings, divided by \(1/8\), are the readings.

Move a held charge along edge e for interval j alone. Restore it and measure the final phase shift \(\ell_e(j)\) relative to the held trial. For a crossing add the direct step, half that impulse and all later impulses on the same edge. On an active stay use \((1/2-\tan(g)/(2g))\ell_e(j)\). Add the held background at the launch. These coefficients give a derivative in drive strength, with scalar phase differences scaled to zero as well. A signed negative coefficient for a return cannot be a classical residence time.

The rule and tolerance 0.001 were fixed after exploratory calculations, before generating the shuffled counts. The exact finite test uses the full drive. No inference of a uniform error for other schedules or longer propagation is intended.

| Home | Codes selected by VT and VH, in trial order | Largest error | Smallest error of next code | Largest error including reserve and uncertainty |
| --- | --- | ---: | ---: | ---: |
| P | 345, 354, 455, 344, 355 | 0.000333 | 0.003005 | 0.000815 |
| W | 345, 354, 455, 344, 355 | 0.000210 | 0.003019 | 0.000515 |

The three digits count the visits to VX, XT and VH. The earliest grouping is 344. Dropping the return correction misses by over .013 in every short-route comparison. The two reserved long routes on 344 give P, P, V, X, T, T and V, V, P, W, Z, Z. They also fit 345. On these paths changing the visit to VH between four and five has no effect. The terminal probabilities .0624663 and .1248481 differ from the [stopped protocol](echo_route.json) by about −.0000328 and −.0001491.

## Two independent field calculations

Write \(E=B+Cq+D\) with balanced launch B, oriented face incidence C and the change D carried by the positive position. Apply the electric and exchange generator \(\chi E^2+g\sum(1-S_e)\) on the group, then the magnetic factor with inverse areas. Here \(\chi=1/108,\ g=\pi/4\), the commutator per face is \(18i\) and the two starting variances are 9. The six rings suffice for five intervals by the measured face support. Each exchange translates the electric reading by the change of charge at its first end.

A tree edge occurs only once, so every path with fixed launch and end has the same sequence of interval endpoints. Within one active interval let x be the fraction spent at the far end. After dropping a common phase the ordered simplex densities for crossing and staying are
\[
  i g J_0(2u)\,dx,\qquad \delta_0-g^2(1-x)J_1(2u)\,dx/u,
  \qquad u=g\sqrt{x(1-x)} .
\]
Their normalized first moments give the two coefficients above. The exact electric phase averages \(D^2+2D\cdot\mu_t\) at each endpoint with weights \(1-x,x\). Squaring the averaged D would lose the detuning.

The Collider calculation pulls the free electric quadratures backwards, using their mean \(\mu_t\) and creation coefficients \(f_t\). For the weighted D the displacement is \(d_t=-2i\chi D f_t\). Multiply the coherent paths in order, with phase \(\sum_{j<k}\operatorname{Im}d_j^\dagger d_k\) in addition to the electric cost. Evaluate the terminal characteristic function at zero, each home setting and both sums and differences. The independent [forward calculation](joint_audit.py) propagates every starting column through both shears, enumerates the endpoint alternatives, uses four nodes from the analytic moments of each continuous simplex density and computes the ordered vacuum product directly. Its [120 bin checks](joint_audit.json) agree with sampled frequencies to within \(4.83\,10^{-8}\). The two-level exponential with variable detuning tests the density separately.

**Numerical control.** For the six-node Gauss–Legendre rule used to generate the counts, bound one fraction on the complex circle of radius 5 about a real point of [0,1], with all other fractions real. In the ordered vacuum product the exponent is
\(-\sum_i\|d_i\|^2/2-\sum_{i<j}d_i^\dagger d_j\), analytically continuing the real fraction in both factors. The measured array bounds allow 1.5 on each path's sum of norms, 1.25 on the terminal insertion, .1 on the norm of one drive derivative and 2 on each free mean magnitude. A single hop changes one integer component between zero and unit magnitude. At a real argument the modulus is at most one. For \(R=5\) a majorant including the continuous scalar density is
\[
 M=g^2(R+1/2)\exp\{2g\sqrt{R^2+1/4}+
 R[.1(3+1.25)+5/108]+(.1R)^2/2\}.
\]
The simplex power series gives the first exponential term since \(|x(1-x)|\le R^2+1/4\). The remaining terms bound the linear and quadratic variations in the ordered product. Cauchy's estimate and the interval quadrature remainder give \(M(6!)^4/[13(12!)^2 R^{12}]\) per variable. At most eight variables occur on the two paths. For all other real integrals and quadratures the total variation is bounded by \(1+g^2/2\), including an atom if present. Telescoping gives an absolute characteristic error below \(2.11\,10^{-9}\) using those bounds. This estimate concerns integration in exact arithmetic. Floating point is checked independently.

**Sampling.** Use \(2^{48}\) simulated trials per joint setting. For each frequency or aggregate allow \(\epsilon=2.5\,10^{-7}\). The Hoeffding union bound for fewer than 3000 readings is below \(4\,10^{-12}\) conditional on the simulated probabilities. The electric angle radius divided by the setting is \(8\arcsin(4\sqrt2\epsilon/|z|)\) for a complex marginal z. Use \(8\arcsin(2\sqrt2\epsilon/.80)\) per held measurement and propagate both ends of the fitted g interval. The allowance is statistical. Rounding of the probabilities to thirteen places and the integration bound are separate. The independent distance comparisons below have their own calibration and trials.

## Recovering the side of the plane

Each home uses its own endpoint class on the tree. P selects P, X, H, Y, Z and W selects K, V, W, T. At the selected end of a tested edge apply a booked quarter turn before and its inverse after the active group. Each acts only on the positive colour. A stay cancels the pair. A departure retains the turn and an arrival retains its inverse. This holds for every coherent history of the specified terminal because the split dynamics preserves the colour. The entire ordered product therefore factors out. Summing over colour changes none of the field probabilities. The largest measured difference in a matched field bin is below \(5.1\,10^{-8}\).

Average over the twelve circular launch filters with a signed terminal answer and fair unresolved sign. A rotation U gives \(f=\operatorname{tr}(U)/3\). The eight single settings select exactly the three crossed contacts on either route. Use both signs on each pair and all eight on the triple. With a unit vector per crossed link,
\[
 G_{ij}=-\tfrac32\langle s_i s_j f_{ij}\rangle,\qquad
 V=3\langle s_1s_2s_3 f_{123}\rangle .
\]
These are the step dot products and scalar triple product. A terminal fraction h gives mean error at most \(3\epsilon/h\) using the two aggregated signs and the miss. Propagate .000019 on each off-diagonal and .000038 on a triple. Every compatible Gram on PVXT has diagonal excess over .105. The three-dimensional realization is therefore necessary and sufficient among Euclidean embeddings of these steps. Both place T between .52568 and .52578 steps from the PVX plane. The measured side reverses with the chosen endpoint class. Z relative to VPW allows zero and lies within .000021 steps.

## One frame for both routes

Let the three steps be \(a,b,c\) and \(-a,d,e\). Turn on the final P to W delivery of the PT trial. The previous unmarked deliveries preserve colour. Pair it with VX and then with PV and VX. These [additional settings](joint_tie.json) give \(r=b\cdot d\) and \(J=\det(a,b,d)\). Put \(a=(1,0,0)\), \(b=(u,s,0)\) with \(s=\sqrt{1-u^2}>0\), and \(h=(-a)\cdot d\). Then
\[
 d=(-h,(r+uh)/s,J/s).
\]
This fixes the rotation about the shared line. The second route determines e in the frame of \(-a,d\). Reversing only J changes the square of TW by \(4|\det(a,b,c)J|/s^2\). Reversing both conventions preserves all the distances.

[Interval reconstruction](joint_frame.py) · [Frozen predictions and velocities](joint_frame.json) · [Independent range readings](joint_distances.json) · [Comparison](joint_compare.py) · [Results](joint_compare.json)

| Pair | Predicted square across both homes | Independent readings rounded to five decimals | Opposite relative side |
| --- | --- | ---: | --- |
| XW | [3.89421, 3.89465] | 3.89443 | compatible |
| XZ | [8.68279, 8.68378] | 8.68328 | compatible |
| TW | [2.89407, 2.89479] | 2.89443 | [3.99944, 4.00056] |
| TZ | [6.78817, 6.78954] | 6.78885 | [7.89340, 7.89545] |

The four fresh readings per receiver use the [earlier interferometer](echo_atlas.md), its own calibration and \(2^{52}\) trials per setting. Their squared-range radius is below .000053. These counts were held out. The earlier echo survey also reported these ranges, so the geometry was known when designing the experiment. The interval reconstruction takes only the measured step comparisons and delivery signs. A separate check exhibits a single common exact shape fitting all 15 squares and all signed returns. Passing both routes through one reflection leaves less than .00000057 steps of disagreement at the six central estimates. Reversing a single relative side misses two independent squares by over 1.104 even with uncertainty.

The [Lean file](JointPassage.lean) checks the scalar identities for cancellation, signs, height, frame alignment, time conversion and the side test. The measurement model, quadrature, physical preparation and continuum identification are outside those identities.

## Consequence for holography

The receivers have a shared spatial registration of field and matter records in this preparation. The [signed Maxwell prediction](RECONSTRUCTION.md#can-the-surface-field-tell-which-side-the-two-observers-occupy) specifies a reading at W and T and bounds the phase and angular errors it tolerates. The [separate sky reconstruction](sky_modes.md) still requires independent angular and timing access. To connect them, fix the launch, sign and receivers before reconstruction. Use the measured directions, clocks and delays of the same events to predict a signed field test at an unused receiver. Reversing the launch must reverse that test while the common distances stay fixed. A claim of gravity requires an additional comparison in which changing the measured source predicts a change in the geometry.

[Replay from the research checkout](RECONSTRUCTION.md#provenance-and-replay)
