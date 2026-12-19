# How far must a closed source extend?

**A positive isolated traceless source cannot stay inside the
small flat ball used to illustrate Shuttle motion.** In that
chart an endpoint root mean square energy radius would have to
be at least the distance light travels in 17 to 58 writes,
depending on the history. The illustrated station radius is
1/32 of the distance light travels in one write. This result tests an interpretation of the
records. The observers have yet to measure the radial extent
of the source.

[Plan](PLAN.md) · [Reader](read.py) · [Twelve histories](bounds.json)
· [Finite algebra](Virial.lean) · [Checks](test_virial.py)

## 1 · What reaches each receiver

Use all twelve [unmodified quiet executions](../quiet/sample/manifest.json).
Homes 0 and 319 verify the same records after delivery. Each
origin uses its active write, reference modular interval
$\pi/(6\log 3)$. Use the [current construction](../current/README.md)
on these histories with their own changing contact orders.
Supply aligned labels, flat inertial coordinates, light speed
one and the fixed centre of the station sphere. Set the unit
of length to the distance light travels in one write.

## 2a · A lower limit independent of static offsets

Read the next opening average after every write except the last,
738 cuts across the histories. Earlier closes can change the
priority and are excluded from this detector. On each history
centre each home's charge over these cuts, then normalize the
weights so $\sum_{t,i}|w_{ti}|=1$. Combine the signed sums of
the three electric reports with these weights. The
[flux comparison](../current/README.md)
gives a reading $y$, standard error $\sigma$ and lower limit
$L=y-5\sigma$. The static prediction misses by at least 7.96
standard errors. All transaction predictions lie within 1.75.
Every history gives $L>0.1841$. Under the conditional independent
Gaussian instrument the union bound on the twelve lower-tail
errors is below $3.44\times10^{-6}$. These limits omit calibration
uncertainty.

Suppose the noiseless sums give changes of physical closed flux
in units $e>0$. Write $\Phi_t$ for the vector of absolute fluxes
with their outward signs. Time centring removes every constant
offset, so $\sum_t w_t\cdot\Phi_t\ge eL$. Hence
$\max_t\|\Phi_t\|\ge eL/\sum_t\|w_t\|$.

For a stronger conclusion assume ordinary Maxwell energy and
disjoint charge-free spherical collars around the stations from
$a=0.005\rho$ to $b=0.02\rho$, where $\rho=1/32$.
Gauss's law fixes flux throughout each collar at the cut.
Cauchy's inequality on a sphere of radius $r$ gives electric
energy per unit radius at least $\Phi_i^2/(8\pi r^2)$. Thus

$$
E_{\rm Maxwell}(t)\ge C(a,b)\|\Phi_t\|^2,\qquad
C(a,b)=\frac{1/a-1/b}{8\pi}.
$$

Some measured cut in each history requires at least $273e^2$
in these length units. The charge unit and apertures are
supplied. The network interpretation requires neither.

## 2b · A necessary condition on three cuts

Suppose the **total** stress in this chart is symmetric,
weakly conserved and isolated, with nonnegative energy density,
positive total energy $E$ and finite second moment. Require
sufficient decay to discard all boundary terms. Write $x$
relative to the fixed centre. Test conservation against
$1, |x|^2$ and $x_i$ to obtain

$$
E=\int T^{00}=\mathrm{constant},\quad I=\int |x|^2T^{00},
\qquad I'=2\int x_iT^{0i},\quad I''=2P,\quad
P=\int\sum_{i=1}^3 T^{ii}.
$$

Symmetry identifies energy flux with momentum density. This
uses the three spatial momentum equations as well as energy
conservation. Integrating twice on the two sides of time $t$
eliminates the unknown first derivative, giving

$$
I(t-h)+I(t+h)-2I(t)=2K,\qquad
K=\int_{-h}^{h}(h-|u|)P(t+u)\,du.
$$

If the endpoint root mean square radii $\sqrt{I/E}$ are at
most $R$, then $K\le ER^2$. In particular the weighted spatial
trace fraction $K/(Eh^2)$ is at most $(R/h)^2$. This is a bound
on the sum of pressures, with no factor of three hidden in $P$.

* **Traceless total stress** gives $P=E$. At least one endpoint
  radius is at least $h$, even allowing arbitrary motion between
  cuts. Two light packets crossing at the centre attain equality.
* **Fixed shell support** at all three cuts gives constant $I$
  and forces $K=0$. Positive kinetic pressure or radiation then
  needs compensation. Static pressureless dust passes this test.
* **Confined radiation** can have a balancing wall. The surface
  traction moment of a uniform radiation bath equals its energy.
  Omitting that boundary term would give the wrong answer.

At $R=\rho$, adjacent cuts allow a trace fraction at most
$1/1024$. The longest symmetric triples starting at label one
give the following constraints. The last column allows the
length per write to vary at fixed station radius, assuming
traceless total stress.

| L2 start | Cuts | Required endpoint radius | Maximum trace fraction | Maximum light distance per write |
|---|---|---:|---:|---:|
| 243191 | 1, 18, 35 | 17 | 0.000003380 | 0.001839 |
| 247191 | 1, 59, 117 | 58 | 0.000000291 | 0.000539 |

All twelve trace bounds are below $3.38\times10^{-6}$.
The argument constrains energy extent in the supplied chart.
It neither measures depth nor selects expansion.

## How much additional energy could permit small radii?

Keep the [timelike trajectories](../current/README.md) and
allow other components with nonnegative integrated spatial
trace. Assume the charges start within radius $a$ of their
stations at each cut and move at speed at most one. No other
current may cross the narrowed collars. For the next $a$
time units, the flux therefore persists on radii $2a$ to $b$.
The minimum station separation exceeds $0.155\rho$. This
duration follows from the motion model, with no new observations
between writes.

Use the same moment identity between initialization on the
reference clock and the last active label $T$. Let
$A_t=\int_t^{t+a}\min(s,T-s)\,ds$. The intervals are disjoint.
The Maxwell spatial trace equals its energy. Weighted Cauchy
gives the conditional requirement

$$
ER^2\ \ge\ K\ \ge\ C(2a,b)\sum_t A_t\|\Phi_t\|^2
\ \ge\ \frac{C(2a,b)(eL)^2}{\sum_t\|w_t\|^2/A_t}.
$$

For endpoint radii at most $\rho$ this requires at least
$3{,}503e^2$ on the weakest history, L2-248191. For
$R=1.02\rho$ it requires at least $3{,}367e^2$. This is a
requirement on the total energy, in units with the light-travel
length per write set to one. There is no independent total
energy or mass reading here.

## Which gravity premise remains open?

A conserved load or an energy ledger supplies no spatial
momentum balance by itself. [Lean](Virial.lean) checks the
finite implications from the moment and aperture inequalities.
The weak conservation equations and the identification of the
stress with the one measured by the entropy comparison remain
[physical premises](../../../../Lean/ObserverPatchHolography/EinsteinBranch/Composition.lean#L33).
The [spacetime paper](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L3324)
likewise includes supporting stresses in a stationary source.

Boundary exchange, negative binding pressure, an unbounded
Coulomb tail with divergent second moment, different time
calibration or a curved background can evade parts of this
test. A competing model should specify the missing stress or
boundary flux and predict a measured change of the energy
distribution or an independent clock or beam response.

~~~sh
python -m model.candidate_laws.unison_shuttle.virial.read
python -m pytest -q model/candidate_laws/unison_shuttle/virial
(cd Lean && lake env lean ../model/candidate_laws/unison_shuttle/virial/Virial.lean)
~~~
