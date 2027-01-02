# Can collisions calibrate a clock without a known particle mass?

**2a and 2b · Conditional result for level-indexed repair v0.1.**
The final law is open. In a worked example, five local encounters
determine a Lorentzian metric up to a positive factor. They also
identify the incoming mass ratio and the outgoing matches. Two
different free directions then determine how the missing factor
changes. A sixth encounter tests the reconstruction by withholding
one outgoing direction and speed. The example uses exact constructed
data. The [paid records at 2035](PAYER.md) show how a fixed link
can mimic a mass comparison on complete spheres.

The aim is to test the [three-return clock](../THREE.md). A common
change in the speed of all its rays can pass the comparisons among
free tips and still bias that clock. Here the measuring signals
need not define the cone of the matter being tracked.

## What the observers must supply

* Match events and read four independent numbers on a common
  neighbourhood. For example, four readers can each record the
  phase at reception of an identified signal from the event in a smooth
  local limit. Check that the marks belong to the same event
  and that this map provides regular coordinates. Require a
  consistent identification across preparations. Start with
  directions and rates of change of these numbers. No reader
  needs synchronized clocks, metre readings or proper time yet.
* Use a chart whose first coordinate increases on the tracks.
  At each two-in, two-out encounter take the four tangent
  directions $x_i=(1,a_i)$, read just outside the interaction.
  Require a common tangent chart and the same metric across
  the encounters at the comparison point. Co-located trials on
  copies need a reproducible geometry. Nearby trials need a
  bound on variation. Separate position, timing and tag errors.
* Test a particular physical account. Four-momentum points
  along the tangent, its sum is conserved and its squared norm
  gives the squared rest mass with signature $(+---)$. The
  incoming pair is massive and the same two masses leave. Exclude
  hidden work, recoil, radiation and a change of internal energy
  independently. For the later scale comparison, require free
  motion for the same metric. These are physical hypotheses.
  The repair rule has yet to establish them.

The coordinate dimension is also a hypothesis. Agreement in a
plane cannot fix the response normal to it. Additional readers
can test the chart by predicting redundant coordinates.

## A metric from lines in the record chart

The four directions at one encounter must satisfy
$$
 f_1x_1+f_2x_2=f_3x_3+f_4x_4,\qquad
 f_i>0,\quad f_1+f_2=f_3+f_4=1.
$$
This follows by dividing momenta by the incoming total first
component. In general coordinates the $f_i$ are shares of that
component. Only in an appropriate laboratory chart are they
energy fractions. The two open segments joining the respective
$a_i$ must intersect. Nonparallel directions of the segments
give unique shares. Skew lines reject the account. Parallel or
collapsed chords need another comparison.

Write $p_i=f_i x_i$. For a possible match of tracks $i,j$,
$$
 p_i^T Q p_i-p_j^T Q p_j=0 .
$$
Each such equation is linear in the ten entries of a symmetric
four-by-four matrix. There are two rows per encounter. An overall
momentum scale, different even at each encounter, drops out.
No tagged mass value enters. Try both outgoing assignments if
the identities are ambiguous. Check the following for **each**
assignment on the complete panel.

1. Rank ten excludes a common nonzero form. Rank nine gives a ray
   up to sign. Check Lorentz signature and require every track
   timelike and on the same future side. Lower rank leaves a
   continuous ambiguity whenever a strictly admissible solution
   exists, since the signature and timelike inequalities are open.
2. On any surviving ray compute
   $m_1/m_2=\sqrt{p_1^TQp_1/(p_2^TQp_2)}$. Compare independently
   repeated preparations. Retain all values if assignments disagree.
3. Given the ratio and the identity of the third track in another
   trial, set $m_2=1$ and form
   $P_i=m_i x_i/\sqrt{x_i^T Q x_i}$ for the first three tracks.
   Predict $P_4=P_1+P_2-P_3$. Check its future side, squared mass
   and the direction $P_4/P_4^0$ against the withheld record.

With only these two linear equalities per encounter, at least five
encounters are necessary to reach rank nine. Extra information,
such as known equal masses across tracks, changes that count.
Under an invertible chart derivative $L$ the normalized vectors
$p_i$ transform by $L$ and a common factor per encounter. Thus
$Q$ transforms by $L^{-T}QL^{-1}$ up to normalization. The
mass ratio and all matching tests survive. A different unknown
map on each track would defeat the argument.

**Vary the total momentum.** Write $P=p_1+p_2=p_3+p_4$ and
$q=p_1-p_3$. The two rows for this pairing say
$Q(q,p_1+p_3)=Q(q,P)=0$ by subtraction of squares. If all $P$
are parallel to one vector $T$, the rank-one form
$Q(T,\cdot)\otimes Q(T,\cdot)$ also kills every row.
Adding a little of it to $Q$ preserves signature and timelike
tracks. Thus the rank is at most eight even for arbitrarily many
scattering angles. The checker includes a boosted example.

## An exact test with a second observer

The [reader](form.py) gets only the four directions per trial.
The [generator](collision.py) uses centre-of-momentum energies
20 and 37, momentum magnitude 12 and incoming directions along
the first axis and its negative. For each trial boost so
$E'=\gamma(E+vp_x)$ and $p'_x=\gamma(p_x+vE)$. Multiply
velocities by $11/10$ and cycle their components to the left.

| Trial | Cycles | Boost $v$ | First outgoing unit direction before boost |
|---|---:|---:|---|
| 1 to 3 | 0, 1, 2 | $3/5$ | $(0,1,0)$ |
| 4 | 0 | $-3/5$ | $(3/5,4/5,0)$ |
| 5 | 1 | $5/13$ | $(-4/5,3/5,0)$ |
| 6, test | 0 | $-5/13$ | $(4/5,-3/5,0)$ |

The successive ranks on the matching branch are 2, 4, 6, 8, 9.
All 31 other assignments have rank ten. The unique normalized
form is $\operatorname{diag}(1,-100/121,-100/121,-100/121)$.
All five ratios are $16/35$. The prediction for trial six is
$(-17039/26450,2376/13225,0)$. A second reader uses
$(t+x/4,x,2y,z)$ and recovers the transformed form, including
its mixed time and space term. The forecast becomes
$(-68156/88761,12672/29587,0)$, as the same change requires.
These are two coordinate checks on one construction.

A resolution test must propagate direction errors through the
chord intersection and the quadratic rows. For example, a row
matrix error of operator norm at most $e$ cannot explain a least
singular value above $e$ on an excluded branch. On a surviving
branch with normalized true null vector, its projection off the
measured least right singular direction has norm at most
$e/s_9$ for ninth singular value $s_9>0$, by expanding in the
measured singular basis. Require separated singular values,
stable signature and a margin from the null cone before using
a ratio. No such error bounds are in the paid books.

## From the ray to elapsed time

Choose any smooth representative $Q$ on an observed neighbourhood.
Write the proposed physical metric as $g=e^{2s}Q$. For a tracked
free path let $U$ be its tangent normalized by $Q(U,U)=1$, and
$A=\nabla^Q_U U$. Obtaining $A$ needs the curve through second
order and **spatial as well as temporal** first derivatives of
$Q$. A sequence of encounters on one worldline alone is insufficient.

Let $Z=\operatorname{grad}_Q s$. Substituting $e^{2s}Q$ in the
connection formula gives
$$
 \nabla^g_XY-\nabla^Q_XY=ds(X)Y+ds(Y)X-Q(X,Y)Z .
$$
Set $X=Y=e^{-s}U$. Free motion gives
$A=Z-Q(Z,U)U$. A second free direction $V$ supplies
$B=Z-Q(Z,V)V$. Write $c=Q(U,V)>1$. Contract each equation
with the other direction and solve,
$$
 U(s)=-\frac{Q(B,U)+cQ(A,V)}{c^2-1},\qquad
 Z=A+U(s)U .
$$
Substitute back into the full second vector equation and test
every further direction. A single direction leaves the component
along it free. Near parallelism amplifies errors. In particular
if $c$ is fixed, errors $e_1,e_2$ in the two numerator contractions
give at most $(e_1+c e_2)/(c^2-1)$ error in $U(s)$.

For an observer following the first free path this directly
determines the change in $s$ along it. For agreement on a connected
region the recovered one-form $Q(Z,\cdot)$ must have zero integral
on every closed path. Then integration from one reference event
defines $s$ up to one constant. Conversely this $s$ gives a metric
for which the tested paths are geodesics by the same equations.
With a different representative $e^{2\lambda}Q$ the recovered
one-form changes by $-d\lambda$, leaving durations unchanged up
to the choice of unit. On any timelike history the observer
compares
$$
 \Delta\tau=\int e^{s(x)}\sqrt{Q(dx,dx)} .
$$
Compare these intervals across matched meetings and with the
three-return ratios. A finite set of loops tests only those loops.
To obtain curvature and compare a gravitational source also needs
controlled metric derivatives and an independent stress reading.

[Exact controls](scale.py) include a changing factor $e^s=t$
for $t>0$ on a flat representative, with a comoving observer and
a second trajectory of constant spatial momentum. They recover
$U(s)=1/t$ for the first observer, whose elapsed time is
$(t_b^2-t_a^2)/2$ in this normalization. The one-form $x\,dt$
passes the local projection equations with suitable accelerations
yet integrates to $-1$ round a unit square. Such readings cannot
come from a single scale. A force that reproduces every required
acceleration can also imitate free motion. The instrument and
isolation checks remain essential. In particular a common mass
factor $e^s$ multiplying the length action of every body in $Q$
produces the same paths as constant masses in $e^{2s}Q$. Ratios
alone cannot distinguish these conventions. An additional signal
claimed to be null can be tested directly by substituting its
tangent in the recovered form.

## A simpler test for common signal drift

For the specific [signal control](../THREE.md#a-bias-that-passes-even-the-fourth-tip-test)
let the local signal speed be $1/h$ in O's frame. On a straight
radial coast at the encounter, take differences of two send and
return phases on O's clock, $s,r$. To first order in the local
limit they are proportional to $\Delta t-h\Delta l$ and
$\Delta t+h\Delta l$. With outward sightline $n$ this gives
$a=n(r-s)/(r+s)=h v$ in the limit. Use an approach to O or
departure from O so the velocity is radial at the event. Require
authenticated prompt reflections, a smooth clock of positive rate,
independent bearings, and $|a|<1$. Clock rate cancels. Arbitrary
anisotropic signal delays need not give a linear chart at all.

Set $H=h^2$. If the tag $1\to3$ preserves rest mass and the
shares differ, then
$$
 H=\frac{f_1^2|a_1|^2-f_3^2|a_3|^2}{f_1^2-f_3^2}.
$$
Require $H>\max |a_i|^2$. Reserve the other pair to test whether
its mass also stays fixed. Trying both assignments uses that test
for selection. A small denominator makes the test fragile. If
the outgoing squared mass differs by $\delta$ in squared total
energy units, the inferred value differs from $H$ by
$H\delta/(f_1^2-f_3^2)$ for $\delta=m_3^2-m_1^2$ in those units.

Without elasticity every admissible $H$ gives a positive mass
on each track proportional to $f_i\sqrt{1-|a_i|^2/H}$. Even an
elastic encounter in the centre-of-momentum frame can leave a
continuum. Nor does one collision prove isotropy. For example,
the first trial has no depth component. The full form test above
addresses that freedom. If the **same** isotropic gain applies
on all legs at each clock launch, the corrected leading reading
is $D_{AB}/H$. The [scalar checks](collision.py) cover 162 exact
reconstructions, as well as skew, inelastic and unresolved controls.
These do not fix turnaround delays or the absolute mass scale.

Run **python -IBS collision.py**, **python -IBS form.py** and
**python -IBS scale.py** here.
