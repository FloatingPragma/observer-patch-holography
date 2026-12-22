# What receiver 0 alone can reconstruct on L1-910326

**One delivered history supports a moving positive and negative
pair and a conditional three-dimensional electric flux description.**
The readings also admit a surface network. A lower bound on light
focusing follows if the same readings are physical electric flux
and the null stress relation holds. The history leaves those
premises, the spatial scale and the sign of expansion open.

[Receiver](one.py) · [Reading and tracks](one.json) · [Independent check](test_one.py)
· [All rotated intervals](overlap.json) · [Trial geometries](views.json)
· [Optical implication](APERTURE.md)

## 1 · Which history enters

Use the [native settlement](sample/shuttle/L1-910326/quiet/home.json)
and [seal](sample/receipts.json) from the [32 fresh starts](README.md).
Receiver 0 makes its last active write at 167, completes reception
at 178 and seals at 179. Its active digest is

~~~
599133846a00e001dca207026c79efa377c5ceb753331e1da701790757c3bbe5
~~~

The archive adapter checks file digests, constructs the actual
origin packets and runs delivery to 0. It checks that receiver's
seal. The decoder uses only the preparation, contacts, appointments
and readings in the resulting inbox. It needs no other receiver's
inbox, seed, separate probe, link matrices or scores from other
histories. It is a late reconstruction. The flux measurements it
scores had already been made by their respective owners. A second
[check at 79](test_views.py) tests agreement separately.

Each origin counts $\pi/(6\log 3)$ per active write in reference
modular units. Three slots within a write give order. Use aligned
local labels only for the proposed geometry. The test of the
contacts and their actual slot order precedes that interpretation.

There are 435 eligible rest intervals with a single pair. Four
have ordered endpoints related by a proper turn. Take the one
maximizing the smaller of the two five-error work lower bounds.
The selected interval has cuts 15 through 127, 113 cuts. The
negative and positive signs start at (19, 45) and finish at
(75, 22). They make 186 and 185 transfers respectively. A proper
half-turn relates the endpoints. No forces or probes were applied.

## 2a · A check on the actual meter readings

This is a follow-up after the [work scan](DISTANCE.md). Allow
for the choice of both the history and the interval. Reserve
eight comparisons per eligible interval, five motion contrasts,
one residual test and two work prices. At five standard errors,
with the same two-sided tail budget for the residual, the union
bound on the conditional error is 0.0020 for this inbox and
less than 0.00875 for all 1,906 intervals over all 32 starts.
This covers the specified comparisons and their selection under
the detector assumptions. It leaves model selection outside
this family unpriced. The [overlap reader](overlap.py) also
reports the slightly less conservative 1% threshold. Three
overlapping intervals on this same start pass that joint check.

| Alternative for the opening flux | Measured contrast in standard errors |
|---|---:|
| Both signs remain at the first locations | 13.09 |
| The report follows the pair one write late | 8.50 |
| Any static pattern at the homes | 7.98 |
| Only the negative path moves, with arbitrary strength at each cut | 6.01 |
| Only the positive path moves, with arbitrary strength at each cut | 5.35 |

The last two tests each allow an arbitrary static pattern too.
See the [nuisance projections](CURRENT.md). The work limit for
the same interval is **7.049** at transfer first and **6.855**
at midpoint. Under the [rest hypotheses](REST.md) an additional
source must cover at least 6.85 units for any fixed mixture,
even allowing a static energy of the ordered pair invariant
under the proper turns. An arbitrary moving background or
changing internal energy remains possible. The readings give no
species assignment or inertial mass.

### A flux bound without a fitted background

Use the following opening means $Y$ on labels 16 through 128.
Let $D$ be signed incidence, positive at the lower home, and
$q$ the signed occupancies at the preceding closes, as rows.
The [conditional covariance](../cycles/METHOD.md) of each row
of $YD^\top$ is $C=3DD^\top$. In particular an intermediate
close cannot be treated as a fresh meter on Shuttle. With
$Q$ obtained by time-centring each column of $q$, set

$$
w=Q C^+,\quad S=\langle w,YD^\top\rangle,\quad
I=\langle w,Q\rangle=3\|wD\|^2,\qquad B=\|w\|^2 .
$$

The observed values are $S=55.4786$, $I=48.3436$, $B=34.1007$.
Every constant home offset cancels. If $f$ is the array of true
meter means up to those offsets, then on the same event

$$
\langle w,f\rangle\ge L=S-5\sqrt I=20.71386\ \text{(rounded)},\quad
\frac1{113}\sum_{t,h}f_{th}^2\ge F=\frac{L^2}{113B}>0.11134.
$$

This is the static-pattern contrast already counted above.
The [finite proof](Aperture.lean) needs no identification of an
individual home as the strongest source.

## 2b · A 3+1D field that predicts this instrument

Set light speed to one, one active reference write to one time
unit, and receiver 0 to the spatial origin. The supplied chart
gives $x_h=(n_h-n_0)/32$ from normalized face centres. Consider

$$
ds^2=-d\tau^2+a(\tau)^2\,d\mathbf x^2,\qquad
a(\tau)=1+c(\tau-15)/112 .
$$

The choices of $c$ below are examples. There is no fit to an
expansion law. Each station is comoving. A sphere of fixed
coordinate radius around the receiver has proper volume
proportional to $a^3$. A change of receiver translates all
coordinates. Increasing the number of delivered reports does
not determine $a$.

Use the [recorded tracks](one.json), equal durations within
each write for the latest legal layers, straight segments
and waits. The two signed bodies remain separate. Smooth
each charge with a unit-integral comoving kernel supported
in radius $0.005/32$. The following construction is for the
selected interval. It makes no claim about survival outside it.

In conformal time $d\eta=d\tau/a$ write $K$ for that kernel
and $e>0$ for the supplied physical flux unit. For $s=\pm1$
and comoving paths $X_s$ use the flat current

$$
j^\mu=e\sum_s s\, K(\mathbf x-X_s(\eta))(1,X'_s(\eta)).
$$

Differentiating along each translation gives $\partial_\mu
j^\mu=0$, also weakly at the piecewise-linear joins in proper
time. One construction takes the flat Maxwell solution with
this current and compatible initial electric divergence and
zero initial magnetic field. An initial Coulomb field suffices.
Free divergence-free radiation remains undetermined. In four
dimensions the identical field two-form solves Maxwell's
equations for $a^2\eta_{\mu\nu}$ with $J^\mu=a^{-4}j^\mu$.
Indeed the volume factor cancels the two inverse metrics
in the divergence equation. See [Côté, Faraoni and Giusti on
Maxwell sources](https://cris.unibo.it/handle/11585/1029781).
Each choice of $a$ uses its own reparametrized current.

At every sampled cut a comoving spherical aperture of radius
$0.02/32$ encloses just the assigned charge if present.
Physical normal electric field scales as $a^{-2}$ and area
as $a^2$ in this transformation. Thus the integral at a cut is
$e q_{th}$. The instrument subtracts the initial reference
$e q_{0h}$, known from the opening charges. The [reader](views.py)
uses the reconstructed positions to compute aperture occupancy
and scores that flux difference on the held opening measurements.
The residual is 8,836.73 on 8,927 degrees of freedom with a
two-sided tail of 0.501. This tests a necessary flux prediction.
It cannot identify the transverse field, the whole detector
law, the force on the carriers or a quantum continuum.

### Which clocks and ranges distinguish these views?

| Final scale | Volume ratio | Maximum speed bound | Bound on sign decision change | Hypothetical return at 16 | At 126 |
|---:|---:|---:|---:|---:|---:|
| 0.5 | 0.125 | 0.138 | 0.0105 | 0.1244 | 0.0630 |
| 1 | 1 | 0.155 | 0.0170 | 0.1250 | 0.1250 |
| 1.5 | 3.375 | 0.220 | 0.0281 | 0.1256 | 0.1870 |
| 2 | 8 | 0.285 | 0.0436 | 0.1262 | 0.2490 |

The [calculations](views.json) bound the local speed of every
trip using the largest scale during its write. For duration $d$
and speed bound $v$, proper time loss is at most
$d(1-\sqrt{1-v^2})$. Carry these losses on each transported
hand and add before squaring. The [unitary comparison](../../unison_spindle/wall_clock/DEPTH.md#from-all-recorded-moves-to-a-bound-on-any-sign-test)
bounds total variation from nominal free turns by 0.70 times
the norm of these losses over 568 moving hand readouts. This
is a sensitivity bound for the prescribed branch, identical
pulses and links and independent signs given the paths. It
does not use a numerical extrapolation of late link phases or
prove time dilation.

The last columns are **predictions for an absent instrument**.
Suppose 0 could send a light signal to home 52 and get an
immediate reflection. At either emission label $\tau_e$, solve
$\int_{\tau_e}^{\tau_e+\Delta}d\tau/a=2|x_{52}|=1/8$ for
the return delay in writes. A sub-write clock and independent
delay calibration could distinguish the examples. The native
delivery seal and [first readability](../../unison_spindle/signal_time/README.md)
cannot supply those light echoes.

### The conditional gravity prediction

Use [Maxwell energy density](https://farside.ph.utexas.edu/teaching/302l/316.pdf#page=184)
in rationalized units. If each physical aperture has area at
most $A$, the summed area integrals of energy density per cut,
averaged over cuts, are at least $e^2 F/(2A)$. These integrals
have units of energy per length. They cannot by themselves
fund the work above.

With the [six-direction null balance](APERTURE.md), common
coupling $\kappa>0$ and nonnegative other null contributions,
the corresponding area integral of mean null Ricci contraction
averaged over cuts and **summed over homes** is at least
$2\kappa e^2 F/(3A)>0.07423\,\kappa e^2/A$. The same lower
bound applies to the area integral of average focusing rate
for the specified twist-free beams. This is a prediction for
calibrated light pencils. Shear and expansion can add focusing.

For the exact spatially flat homogeneous metric above,
$H=\dot a/a$, $R_{00}=-3(\dot H+H^2)$ and
$R_{ij}=(\dot H+3H^2)g_{ij}$. Unit-energy null directions
then give $R_{\mu\nu}k^\mu k^\nu=-2\dot H$. With synchronized
cuts and 80 positive areas bounded by $A$, the
[finite consequence](Expansion.lean) is

$$
\frac1{113}\sum_t[-\dot H(t)]\ \ge\
\frac{\kappa e^2 F}{240 A^2}.
$$

The implication uses null Ricci directly. It cannot be inverted
from a focusing bound alone. It excludes constant $H$ only
under all these premises on the actual apertures. It leaves
both signs of $H$ possible. Local curvature can also invalidate
an exactly homogeneous metric. The nonconstant examples still
need a conserved total stress and the remaining gravitational
equations. None is an established self-gravitating solution.
No physical area, universal coupling or independent light response
has yet been read on this history.

~~~sh
s=model.candidate_laws.unison_shuttle.rest
python -m "$s.one"
python -m "$s.views"
python -m pytest -q model/candidate_laws/unison_shuttle/rest
~~~
