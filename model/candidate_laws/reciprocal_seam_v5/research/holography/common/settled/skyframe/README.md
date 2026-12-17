# Which angular changes preserve a common reception?

[Plan](PLAN.md) · [Experiment](frame.py) · [Counts](result.json) · [Independent checks](test_frame.py)

**2a · AC and DB on fork 204.** Use the [six registered homes](../sky/METRIC.md)
of v5 Level 202, job 20261216-v5-r13952-02, shot 0, seed 2026120202,
[manifest](../../../../../cloud/receipts/level202-r13952/manifest.json)
SHA-256 e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a.
AC incidence is one half throughout. Match copies by launch class, direction
and aperture. The seven opening views identify the homes. The following
measurements are simulated continuations. Direction and clock tests use
different copies. No pulse count measures elapsed time.

## A receiver blind to the transmission flag

On an AC opportunity the source lights a chosen pole with probability $m$.
Use the [native pole preparations](../sky/sky.py), including the heralded X
preparation with success $1/2$ per attempt. Under the sharp sign rule the
receiver sees the output of the following aperture. On **every dark or
failed AC trial** give the receiver a fair mixture of A and C instead.
An AC turn from A, sharp read and retained position suffice. Recover a
failed helper hit by full transfers first. Preserve BD blanks. The switch,
fair replacements and restriction to the final signs are supplied. The
controller records all failures separately. Giving the receiver the switch
record changes the instrument.

On C–H–J let 0 visit CH and 1 visit HJ. Require H,J empty at the end
of each word. Conjugate by the AC swap to apply a word on A. This keeps
DB out of the helper measurements. The equivalent mirrored implementation
agrees up to a common phase. Read the signs at AC or send by the
[fixed transfer](../sky/METRIC.md) to DB. The counts distinguish the
controller's signal signs, replacement signs and BD, in that order.

| Words on A and C | Successful amplitudes up to common phase | Pass on +Z and −Z | Gain $g$ |
|---|---|---|---|
| 0010100010110 and 01000100010 | $(15-3i,5-i)/16$ | $117/128,13/128$ | $39/128$ |
| identity and 0010 | $(1,1/2)$ | $1,1/4$ | $1/2$ |

Exchange the words for the opposite aperture. For the crossed aperture
conjugate by one AC turn using its three-visit inverse. Applying opposite
apertures in series succeeds with probability $g^2$ in every direction.
The measured square roots are .304624 and .499832. The reference aperture
passes with calibrated probability $g$ independent of direction. Comparing
the two opposite apertures directly needs no reference switch.

## 2b · Past light cone test

Assume a de Sitter radius $a$, the same reception and common length units.
In embedding coordinates divided by $a$ take the reception to be
$(0,0,1)$ and a past light event to be $(-r,r n,1)$ with unit bearing $n$.
A change of frame fixing reception acts on the first four components
by a Lorentz transformation. Therefore the following quantity is invariant
for any two matched events
$$
r_i r_j(1-n_i\cdot n_j).
$$
Writing $D_i=r'_i/r_i$, each ratio of angular chords
$H_{ij}=(1-n_i\cdot n_j)/(1-n'_i\cdot n'_j)$ equals $D_iD_j$.
Three rays give $D_0=\sqrt{H_{01}H_{02}/H_{12}}$. One chord adds a
fourth ray and two chords test consistency. Infinitesimally
$d\Omega'=d\Omega/D^2$. Four independent rays with matching products
fix the linear isometry by their Gram matrices.

For a pure launch the two sign intensities and their transverse comparisons
form the null vector $(1,n)$. A diagonal amplitude ratio $h:1$ multiplies
the transverse components by $g$ and transforms the time and Z components
by $g$ times the matrix with diagonal $(h+h^{-1})/2$ and off-diagonal
$(h-h^{-1})/2$. Its determinant after removing $g$ is one. Thus the
pass probability is $gD$, the output bearing is the transformed direction,
and the public mean with fair replacements is $mgD n'$. The reference
mean is $mg n$. This proves the invariant for the prepared apparatus,
including equal-gain opposed and crossed comparisons. It is local and
also holds in flat spacetime.

Bright directional banks at +Z, −Z, X and Y forecast independent $m=3/4$
banks. Across both word pairs and all three comparisons, the largest radius
residual is .00822 and the largest invariant residual .00272. Each setting
uses $2^{22}$ primary trials. Conditional on the AC counts, Hoeffding over
192 sign means gives simultaneous vector error below .00753 with failure
probability at most $10^{-6}$, hence product residual below .0605.
A sharp intervening AC mark merges X and Y and destroys their angular test.

## A separate clock and two controls

For a +Z lamp set $m=32/39$ or $1/2$ to place the reference at $r=1/4$.
The [paired clock](../skytime/README.md) uses all final AC opportunities
and one fresh local turn per sign. Compare the static lapse proxy
$N=\sqrt2 K/2^{20}$ from $K$ ticks. The angular forecast on independent
copies is $N'=\sqrt{1-D^2(1-N^2)}$.

| Amplitude ratio | Forecast | DB measured | Successful mixed signs only | Opposite aperture forecast / AC measured at $m=3/4$ |
|---|---:|---:|---:|---:|
| 3 | .65594 | .65915 | .48266 | .99708 / .99706 |
| 2 | .86598 | .86618 | .67411 | .98229 / .98124 |

The renewal standard deviation bound per bank is below .00113 in lapse
units. The clock forecasts also use noisy input readings. These rates
describe assigned static stations through the events, distinct from a
moving source's frequency or elapsed time on a shared worldline.

Feeding a mixed input directly through the filter and conditioning on
success yields $z'=(z+\beta)/(1+\beta z)$, $\beta=(h^2-1)/(h^2+1)$.
At $h=3,z=1/4$ it gives $7/8$ instead of $3/4$, rejecting 1,343,335 AC
attempts before $2^{21}$ successes. The squared clock ratio is .53618
versus $15/28$. At $z=-3/4$ it gives $+1/8$ where the ray requires $-1/4$.

The source switch is essential. Equal mixtures of opposite lit poles
and an unlit fair source have the same incident signs. Their output
Z means differ by .3046875 or .28125. Any fixed one-use map on the
untagged mixed input, even conditioned on success, yields an affine
ratio $(az+b)/(c+dz)$. Mapping zero to zero and two positive radii
with a common nonzero slope forces $b=d=0$ for $c>0$. The negative
half must then have the same slope. The ray test requires reciprocal
slopes. The prepared comparison supplies additional launch information.

## Visibility at radius 3/4

The reference lamp reaches only $r\le g$. Test $3/4$ geometrically from
the measured pure transmissions, separately from that preparation limit.
The common static patch requires transformed radius below one.

| Ratio | Past +Z | Past −Z | Past transverse | Simultaneous ±Z | Simultaneous transverse |
|---|---:|---:|---:|---:|---:|
| 3 | 2.25 | .25 | 1.25 | 1.25 | .75 |
| 2 | 1.5 | .375 | .9375 | .9375 | .75 |

For simultaneous inputs the initial embedding time is zero, so only the
parallel spatial component gets the factor $\gamma$. Reversing the
aperture exchanges the two axial past predictions. Crossing rotates the
axis to Y. No evidence here identifies the prepared lamps as photons,
the matched copies as identical emission events or the aperture changes
as physical motion.

From the RER root run

    d=model/candidate_laws/reciprocal_seam_v5/research/holography/common/settled/skyframe
    .venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.skyframe.frame
    .venv/bin/python -B -m pytest -q -p no:cacheprovider "$d"
