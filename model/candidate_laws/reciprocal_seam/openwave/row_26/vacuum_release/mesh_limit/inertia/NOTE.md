# Two local energy measurements predict the release

A pulse that changes the phase of each possible local electric flux by a
known amount separates two sources with **identical opening work and
identical tag recoil**. The same comparison at the receiver distinguishes
two packets with the same momentum–energy curve. For the
[retarded experiment](../../retarded/NOTE.md), the product of the two
measured responses predicts the leading inward acceleration. Neither
reader needs the tag's identity or a charge value as input. Both depend
on how the apparatus couples to electric flux.

A second test on the [closed meshes](../README.md) uses exchange
spectroscopy alone. At a single station on Level 4 two probabilities
predict 36 initial accelerations at three other stations. These tests weigh
a particular response of the prepared matter. An identification with
ordinary mass, gravitational strength or proper time remains open.

[Phase scans](twists.json) · [Simulation](twist.py) · [Spectra](readings.json) ·
[Closed-mesh calculation](measure.py) · [Tests](test_inertia.py) ·
[Finite algebra in Lean](Twist.lean)

## One local phase dial, two different readings

Use matched preparations and apply $e^{iθQ_X}$ on a randomly selected
owner $X$ **only on the calibration copies**. Here $Q_X$ is the sum
of outward electric fluxes in the [native units](../../../../../SPEC.md#electric-seams).
By Gauss balance this makes a relative phase between alternatives
without reading which one occurred. The calibrated flux phase and
coherent controls are supplied. For a pair of alternatives differing by
$n$ units at that owner, the even part of an interference term acquires
the multiplier $\cos(nθ)$. The openings below are real. One may also
average the two phase signs on separate copies.

One swap has possible write magnitudes $0,1,3,4$, from differences of
the native values $-3,0,1$. For the probe the two histories have the same
single moving tag, so the same list applies to their endpoint difference.
At $θ=0,π/3,2π/3,π$ let $f_0,f_1,f_2,f_3$ be the mean readings. Put

$$
 Df=(43 f_0-48 f_1-16 f_2+21 f_3)/6.
$$

On the four cosines this returns $n^2$ exactly, hence $Df=-f''(0)$.
A shorter version uses the three settings with $\cos θ=1,-3/4,-2/5$,
weighted $(-113,-512,625)/21$. The four ordinary angles have less
rounding amplification. A scan with zero and only one nonzero angle
cannot recover this curvature for arbitrary mixtures even of the first
and third harmonics. It would need $1-\cos(3θ)=9(1-\cos θ)$ with
$1-\cos θ\ne0$, impossible since their ratio is $(1+2\cos θ)^2$.
The [Lean check](Twist.lean) proves both finite combinations on the
stated harmonic span. A two-unit write would alias four in the standard
scan. The [independent test](test_inertia.py) includes that failure.

### Source owners

Use the [four occupied sites](../../retarded/source/NOTE.md) in path order
and choose one of those four uniformly for the phase. Read the sum of the
nine odd probabilities after the phase, on fresh copies for each contact.
Compare high and low openings to obtain $\overline{\Delta W}(θ)$.
The six exterior contacts bring in an upper absent from the opening,
giving constant diagonal terms. Each internal exchange changes the flux
on two of the four sites. Its off-diagonal contribution to the work
contrast acquires the factor $(1+\cos(q_eθ))/2$. Thus

$$
 \chi_A=2D\overline{\Delta W}=\sum_e q_e^2\Delta E_e .
$$

Here each $\Delta E_e$ is the changing coherent term on a driven contact,
split by write magnitude if needed. The source must drive the terms
included in this comparison. A parked change would give no field signal.
All three source calibrations keep sharp stock probabilities unchanged.

### Receiver owners

Prepare the tagged packet on six sites. Uniformly rotate its real
amplitude vector $u$ over the six cyclic placements and normalize.
Write $b=\sum_j u_j u_{j+2}/\sum_j u_j^2$. The equal ring has $b=1$.
On the **isolated** launch, choose one of the six sites uniformly for
the phase. Retain all final field outcomes. Coherently choose among
three matchings, execute one complete dressed exchange and recombine
the control. The uniform port has amplitude $A/3$ on the tag, where
$A$ sums the three allowed hops. If $H=D_0-A/2$ is the release
generator, its probability $P$ is $4\langle(H-D_0)^2\rangle/9$.
Here $D_0$ is the common diagonal. Only this calibration uses the
controlled matchings. The free landing has no such control.

The three return paths leave a diagonal contribution $1/3$. At each rim
site two neighbours can reach the same landing. Only two choices of the
phase site affect their interference. In a regular chart with flat
two-hop visibility $F_2$,

$$
 \bar P(θ)=\frac13+\frac{2b F_2}{9}
      \frac{2+\cos(pθ)}{3},\qquad
 \chi_B=\frac{27}{2}D\bar P=p^2 b F_2 .
$$

The expression also holds with the mean visibility for a nonuniform
ring. The numerical acquisition sums the two complex amplitudes at each
landing and all single-parent exterior exits. A fixed orientation gives
the same phase-averaged scalar on the regular chart. Uniform rotation
matters for transferring this number to the directional release.

### Prediction and tests

In the [retarded derivation](../../retarded/ASYMPTOTIC.md), each
source term contributes $q_e^2\Delta E_e$ and the equal probe ring
contributes $p^2F_2$. For the rotated packet, every pair separated by two
corners has its original coherence multiplied by $b$. This multiplies
the initial acceleration including the derivative through the rest kick.
The one-hop readings for velocity and mobility are both multiplied by
the same adjacent correlation, positive on the tested packets. The
zero-velocity solution is unchanged. With $N$ pointing away from the
source, and $K,c$ from the regular field propagation, the result is

$$
 \left.\partial_\epsilon\Delta\ddot X\right|_0
 = -\frac{\pi K^2}{128c}\chi_A\chi_B\frac{N}{R^2}
      +o(R^{-2}).
$$

This uses the middle-contact drive or the
[phase-corrected three-contact drive](../../retarded/all_contacts/NOTE.md)
with its prescribed orientation and spectator averages. Each writing
term in the partner test has the same two source charge orders as that
calculation. The bare outer contacts have an additional frequency which
the opening scan does not measure. The derivative is in source exposure
per paired field comparison, with the release on the local exchange
hand. The large-range limit follows the weak-drive derivative. The
numerical constants use the c5 flat integral for the simulated
acquisition. Only the resulting four readings per scan enter the
curvature reader.

| Source change | Opening work gap | $\chi_A$ | Predicted coefficient for equal lower ring |
|---|---:|---:|---:|
| Middle sign mean 0 to −1/4 | 0.060032136099 | 0.9605141776 | $2.108918\times10^{-6}$ |
| Red with lower, sign mean 1 to 1/2 | 0.040021424066 | 0.6403427851 | $1.405945\times10^{-6}$ |
| Red with blue, matched sign contrast | 0.040021424066 | 0 | 0 |

The last two have identical unshifted parities on every contact and
identical red-tag recoil, as [checked independently](../../retarded/all_contacts/test_partner.py).
The new measurement separates them without inspecting the partner.
The lower and colour receiver rings give $\chi_B=8.4084827494$ and
$0.9924747322$. After dividing the first source prediction by the
measured gap, the nine previously available
[stopped-probe comparisons](../../retarded/probes/readings.json)
at 167 field comparisons give 0.982397–1.005033 times prediction,
rounded outwards. They test the middle drive at radii 16, 32 and
$16\sqrt3$ on the regular chart. The partner and new packet
coefficients are analytic predictions. No new distant propagation
or laboratory trial is claimed.

## Independent test with no flux phase

On the fully enrolled Level 4 sphere of release
`20261203-electric-seams-v1`, seed 2026120113, run manifest SHA-256
`dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a`,
observer 228 collects the readings on face 21. The simulator uses
the [same Gauss dressing, background, distant compensators, exchange
hand and local ruler](../../cone/README.md) as the cone experiment.
The archive supplies the wiring. All reported measurements here are
commissioned probabilities. The field advance is parked during the
material comparison.

1. Measure the single uniform port $P_1$ above without the phase.
2. On other copies erase opening position coherence by random phases.
   Make three coherent matching choices using separate control registers
   and count the joint uniform port $P_3$. Its amplitude is $A^3/27$,
   giving $64\langle(H-D_0)^6\rangle/729$ on the dephased bank.

The trivalent patch is regular out to the needed three steps. The
[code](measure.py) checks the three matching directions at each departure.
All 27 paths from each start contribute. Joining two triples at a common
landing gives a six-step return. On a tree the five radial path shapes
have multiplicities 12, 12, 18, 18 and 27, all exactly retraced after
cancelling immediate reversals. In this patch six more paths traverse
one of three adjacent hexagons in either direction. Their electric records
retain the full loop visibility. No shorter reduced cycle exists.
With $K_{2j}$ the six two-hop costs and $L_f$ the loop costs at each
starting owner, the two probabilities obey

$$
 \frac{9P_1-3}{2}=b\,\overline{e^{-\alpha K_{2j}}},\qquad
 \frac{729P_3-87}{6}=\overline{e^{-\alpha L_f}} .
$$

The loop mean counts each face once per incident starting owner.
On the declared c5 chart the loop stencil is $C^TC\,\delta_f$.
All 18 calibrated costs are strictly positive, making the second
equation strictly decreasing in $\alpha\ge0$. Solve it and use the
first equation to recover $b$. This assumes one common write magnitude
for the alternatives in a given bank. Mixing different tags without
labels does not satisfy that premise. The nonuniform geometry costs
come from the c5 field calibration, including only the station,
address and two-hop cost columns of the
[earlier receipt](../../cone/measurements.json) for the release
calculation. Its acceleration columns are unused.

For each of faces 4, 9 and 43 the finite vector prediction is
$b\sum_j v_j e^{-\alpha K_{2j}}/12$. As an independent check,
differentiate the terminal probabilities, adding all pairs of one-hop
paths and the interference of each two-hop path with no hop. The
[developed three-sector ruler](../../cone/histogram.py) assigns the
height of every reached owner. The comparison is retrospective.
The [36 nominal results](readings.json) agree within $2\times10^{-11}$
pitch per squared exposure. The mesh asymptotic coefficient is
$\alpha b\exp(-\alpha K_2)gJ(6/5)/192$ with the **flat** $K_2$
and the [existing transfer hypotheses](../LIMIT.md).

| Lower opening before random rotation | Inverse recoil at face 21 | $P_1$ | $P_3$ | Face 4 prediction × $10^6$ | Direct × $10^6$ |
|---|---:|---:|---:|---:|---:|
| All six equal | 0.16297421 | 0.541099 | 0.125267 | 55.611704 | 55.611703 |
| $(1,1,1,0,0,0)$ | 0.10864947 | 0.402588 | 0.125267 | 18.537235 | 18.537234 |
| $(1,2,1,0,0,0)$ | 0.10864947 | 0.367961 | 0.125267 | 9.268617 | 9.268617 |
| $(1,1,0,0,0,0)$ | 0.08148711 | 0.333333 | 0.125267 | 0 | 0 |

The recoil column is from separate opposite-kick
[half-exchange bins](../../recoil_mass/README.md). The middle two
nonnegative packets have the same adjacent correlation $2/3$ and
therefore the same entire mean exchange work curve at every kick.
Their two-step correlations are $1/3$ and $1/6$. This explains the
exact factor of two at every station. A mobile vacancy gives zero
response even though its first port still distinguishes the openings.

For the **equal coherent ring only**, the flat inverse recoil $B$
satisfies $6B=\exp(-\alpha K_1)$ and $K_2=3K_1$ by the dual triangle.
The coefficient can then be written
$-(6B)^3\log(6B)\,gJ(6/5)/(192K_1)$. Even there the dependence
on recoil is nonlinear. The two equal-recoil packets show why the
larger family needs another comparison. The spectral and phase scans
identify an electrical interference response. They leave open the
source of the cone, freely translating bodies without parked supports,
and a universal coupling to mass in physical units.

## Precision and replay

Counters round ideal means to $10^{-12}$. For the four-setting scan
the absolute weights sum to $128/6$. Rounding contributes at most
$4.27\times10^{-11}$ to the source response and $1.44\times10^{-10}$
to the probe response before display rounding. In the six-step test
the loop mean has error at most $729/(12\times10^{12})$. On
$0\le\alpha\le0.126$, its slope magnitude exceeds 1.88 by the recorded
loop extrema, so the associated scale error is below $3.24\times10^{-11}$.
Clip a neutral loop mean just over one to the physical endpoint.
These are counter bounds only. The numerical comparison includes
rounded geometric inputs and is no bound on floating error, finite
range corrections, laboratory noise or fidelity of coherent controls.

From RER with the Level 4 archive and sibling Collider available, run

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.mesh_limit.inertia
d=model/candidate_laws/reciprocal_seam/openwave/row_26/vacuum_release/mesh_limit/inertia
python -B -m "$m.measure" --verify
python -B -m "$m.twist" --verify
python -B -m pytest -p no:cacheprovider -W error -q "$d"
f="$PWD/$d/Twist.lean"
(cd Lean && lake env lean -j2 -DwarningAsError=true "$f")
~~~

The local Lean check used the matching mathlib environment in
`../everything-settles/lean`. It verifies the finite scalar reductions.
The graph walk count is separately enumerated in the tests. Propagation
and passage to the limit remain the mathematical arguments linked above.
