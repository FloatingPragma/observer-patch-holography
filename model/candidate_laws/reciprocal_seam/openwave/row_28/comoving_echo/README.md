# What repeated returns can tell an observer about acceleration

**A tighter reduction of the same recorded angles** gives [simultaneous limits for both kinds of motion](../sky_radar/angular/README.md). On the Level 202 double-pulse clock, rates from 0.007115 per reference radian are excluded for a free reflector and rates from 0.000220195 for one following the expansion. A stationary flat path passes. The original analysis below retains its own uncertainty calculation for comparison.

The same seven clock comparisons now have joint counts from the two identified journals. A one-volume-per-origin decoder gives a minimum Level 202 scale growth far outside the conditional clock interval. [Exact spatial-volume test](volume_bridge/README.md) · [Free, held and receding control observers](consensus_range.md)

A central observer challenged the same neighbouring beacon seven times. On both Level 13 and Level 202, the preselected slot-zero neighbour read each challenge one appointment after launch and the centre received its acknowledgment at the next appointment. The return durations stayed near 1.448 radians on the single-pulse central hand. Comparing repeated durations bounds how much a proposed comoving region could have expanded during these readings. Comparing the beacon’s clock to the central clock tests a second interpretation involving acceleration of the receiver. Each interpretation requires its own propagation and clock premises. [Measurements and click counts](results.json)

## Which records were compared?

The inputs belong to release `20261203-electric-seams-v1`. The Level 202 comparison uses the added passive beacon instrument on the certified radius-3,000 central prefix. Its 5,767 origin records through version 64 and all four material input digests match the released journal and the documented replay. On Level 13 we drew fresh hand measurements and rebuilt the local first-arrival histories from bilateral enrollment. Every one of observer 0's 4,816 native origin, load, version and ingress readings matched the independently stored query band. The Level 13 replay used 5,015 native material and neighbour rows. The receipt binds the full query band through its release manifest and fingerprints the extracted local material rows. [Protocol and controls on Level 202](../beacon_observation/README.md) · [Release and manifest hashes](../../../cosmology/provenance.json)

A hand crossing a full turn triggered an identified challenge. The beacon could forward the acknowledgment only on an actual productive comparison carrying a fresh native fact. We used launches 9, 18, 27, 35, 44, 53 and 61, including every launch through the tested window. The centre on Level 202 received all 21 replies across its three gateways. Observer 0 on Level 13 received 14. All seven challenges through slot one reached native observer 3, but only three native facts used that ingress through version 64, and no reply to these challenges reached observer 0 before the window ended. Censoring depends on the availability of a productive service route. [Recorded routes](results.json)

The central hand had single- and double-pulse settings on separate preparations. Each hand reading comes from two quadratures with 8,388,608 matched preparations per quadrature. A union bound on the 780 frequencies in four central and two remote phase panels, combined with the calibrated click contrast, gives a simultaneous 99% allowance of 0.008272 radians per timestamp. The bounds below include all seven returns. They allow a common unknown conversion from phase to proper duration. The later clock's pulse setting was intentionally doubled. [Phase calibration](../../../CLOCKS.md) · [Count reduction](measure.py)

## Repeated returns from one comoving reflector

Suppose the centre and beacon are freely comoving in a spatially flat expanding vacuum geometry, with scale factor $a(t)=a_0 e^{Ht}$. The centre measures proper time, both legs follow radial light propagation and the beacon reflects immediately. With launch and return times $s_i,r_i$ on the central clock and comoving beacon radius $\chi$, every round trip then satisfies

$$
\int_{s_i}^{r_i}\frac{dt}{a(t)}=\frac{2\chi}{c}.
$$

Only the *constancy* of the right-hand side enters the test. Writing $D_i=r_i-s_i$, two launches $s_j>s_i$ on a positive constant-rate branch must satisfy

$$
e^{H(s_j-s_i)}=\frac{1-e^{-H D_j}}{1-e^{-H D_i}}.
$$

A later echo must take longer. Exact equality of two positive return durations excludes a strictly positive rate on this instrument and branch. The finite implication takes the common light-flight integral as its premise. The archive directly measures tagged service timings and calibrated hand phases. The physical identifications of that service and clock remain open. [Finite implication in Lean](ComovingEcho.lean)

To propagate timestamp uncertainty, form the shortest and longest possible comoving integral for each launch using the inner and outer endpoints of its simultaneous phase box. A common range exists precisely when all seven intervals intersect. The ratio of an early integral to a later integral increases strictly with the candidate rate. Its logarithmic derivative is the difference between the two exponentially weighted mean times, which is positive for disjoint ordered windows. Pairwise comparisons therefore bound the rate by one-dimensional root finding. All fourteen measured timestamps are distinct, so the endpoint boxes permit a separate continuous choice of flight integral on each return. The first and seventh returns limit the upper endpoint in all four panels. [Interval calculation and raw phases](measure.py)

| Preselected beacon | Maximum change in scale, one pulse | Maximum change in scale, two pulses |
| --- | ---: | ---: |
| Level 13, observer 0 to observer 268435456 | 2.346% | 1.171% |
| Level 202, centre to slot-zero beacon | 2.358% | 1.195% |

Each bound spans the first to the last launch, 52 appointment intervals. Zero expansion remains inside every enclosure. On the freely falling vacuum branch, relative acceleration obeys $\ddot a/a=H^2$. The double-pulse upper bounds on $(\ddot a/a)(\Delta t)^2$ are 0.0001355 at Level 13 and 0.0001410 at Level 202. These bound a dimensionless relative acceleration under the indicated physical interpretation. An absolute value in inverse seconds squared also needs the proper duration in seconds. A freely falling receiver on this branch reads zero local proper acceleration.

A supplied constant positive rate of 0.01 per central radian makes the later prompt returns longer. With the same timestamp resolution the Level 202 single-pulse analysis recovered 0.009493–0.010509 per radian and excluded zero. A static link with progressively longer turnaround waits reproduced every one of those same positive-control returns. The required additional waits increased from zero to 0.668 central radians. The measured material comparison acknowledges an available message on its next productive appointment. An independent prompt-light or turnaround calibration is therefore consequential. [Positive control and static delayed replies](results.json)

## A receiver that is itself accelerating

Constant proper acceleration is a different physical inference. In flat spacetime consider a Born-rigid beacon held on the receiver’s acceleration axis. Let $g_\parallel$ be the signed receiver acceleration in the direction from the receiver to the beacon. The local metric along this axis is $ds^2=-(1+g_\parallel x/c^2)^2c^2dt^2+dx^2$. The ratio of proper beacon period to received period is $q=1+g_\parallel x/c^2$. Integrating the prompt outgoing and returning null legs to that same station gives $g_\parallel T/c=2\log q$, where $T$ is a central round-trip duration. The measured seven crest tags and seven challenges supply the corresponding period and echo observations on this declared instrument. [Accelerated-frame derivation](https://arxiv.org/abs/1211.0222) · [Matched phases](results.json)

On the single-pulse arm, combining the common return-duration interval with the elapsed phase from first to last launch gives the following signed bounds on $g_\parallel\Delta t/c$. For Level 13 the interval is [−0.04653, +0.04589]. For Level 202 it is [−0.04750, +0.04490]. These bounds assume a collinear rigid beacon, equal proper-clock gains and prompt reflection. Both admit zero. No measured bearing identifies that beacon with the acceleration axis.

The bearing matters even with perfect timing. Choose a beacon a transverse distance $Y$ from the central worldline at the same Rindler height. Its proper rate then equals the central rate for every acceleration $g$. Writing the two worldlines as hyperbolae of common radius $c^2/g$, a null leg between them gives $Y=(2c^2/g)\sinh(gT/(4c))$. Thus for *every* $g>0$ a choice of $Y$ reproduces the same two-way duration and unit period ratio. Independent ranging, a calibrated longitudinal bearing, or a local accelerometer would discriminate these geometries. This ambiguity concerns the specified direct beacon readings. Further tour observations impose separate constraints. [Transverse controls](results.json) · [Measured three-beacon tours](../waist_test/README.md)

Run from the RER checkout with the mounted electric release and the Level 202 hand replay receipt in the cosmology directory. The command uses bounded local material reads on Level 13. The Lean command runs from its subproject.

~~~sh
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_28.comoving_echo.measure "$archive" --output /tmp/comoving-echo.json
cmp /tmp/comoving-echo.json model/candidate_laws/reciprocal_seam/openwave/row_28/comoving_echo/results.json
(cd Lean && lake env lean ../model/candidate_laws/reciprocal_seam/openwave/row_28/comoving_echo/ComovingEcho.lean)
~~~
