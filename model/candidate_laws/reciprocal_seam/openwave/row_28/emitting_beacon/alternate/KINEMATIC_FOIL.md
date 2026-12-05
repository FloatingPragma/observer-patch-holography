# A stable beacon can mimic the entire two-clock log

The four-epoch emitting-beacon test needs more than a fixed emitter
frequency and matching mark IDs. A beacon with a steady local carrier
but appreciable **proper acceleration** can produce the exact same
emission and reception clock records in flat space. An independent
bound on the beacon's acceleration, with controlled bearings and
receiver motion, removes this particular alternative. The construction
below is an exact analytic instrument control, not a new native reading.
[Clock records and finite error control](kinematic-foil.json)

## Two descriptions that agree on every mark

Use clock-time units for space (distance divided by the calibrated
speed of light). The central receiver records a succession of marks at
proper times \(v\). A distant stable emitter reports the same IDs and
its own emission proper times \(s\). A freely comoving emitter in
flat expanding FLRW with constant \(H>0\) and nonzero comoving distance
gives, in one common-coordinate representative,

\[
e^{-Hs}=e^{-Hv}+B,\qquad
g(v)=\frac{\nu_{\rm emit}}{\nu_{\rm receive}}
    =\frac{dv}{ds}=1+B e^{Hv}.
\]

Separate local origins are allowed. Changing the origin of the
emitter's log does not change \(ds/dv=1/g(v)\) or any pairing of proper
intervals. A fixed source oscillation yields all received phase
differences by composing its local phase with \(s(v)\).

For a flat kinematic control let the **inertial** central receiver sit
at the origin and let the arrival bearing be constant. For emission
on the radial line of that bearing write Minkowski null coordinates
\(v=t+x\) and \(u=t-x\). An inward ray from \(x>0\) then reaches the
receiver at the proper time \(v\). Select a timelike emitter with

\[
\frac{ds}{dv}=\frac1{g(v)},\qquad
\frac{du}{dv}=\frac1{g(v)^2}.
\]

The flat metric is \(-du\,dv\) on this line, so the first relation is
indeed the moving emitter's proper clock. A constant in \(u\) places
the emitter initially at \(x=2\). Its distance remains positive as
\(g>1\) gives \(dx/dv=(1-g^{-2})/2>0\). Each mark arrives along the
direct null ray, without a reflection, relay, delay, source chirp,
or redefinition of either clock. It need not be a geodesic.

This is stronger than fitting four measured frequencies with a
programmed chirp. It agrees on the proper emission times, proper
reception times, matching mark IDs, the stable source carrier, and
the constant bearing for the whole interval. The emitter's local
proper acceleration is not among those records. A directly
measured **range**, if separately available, need not agree either.
[Earlier chirp control](../../volume_readout/level13_field_signal/MIRROR.md)

## One way to distinguish them with a bounded measurement

For the stated radial setup the emitter's Minkowski rapidity is
\(\rho=\log g\), and \(|a|/c=|d\rho/ds|\). The smooth prescribed
foil needs \(a/c=g'(v)=H(g(v)-1)\). Even with only two identified
marks there is a held check that does not fit the intervening
acceleration profile at all:

\[
\int_{s_a}^{s_b}\frac{|a|}{c}\,ds
\ \ge\ |\log(g_b/g_a)|.
\]

This is a bound on integrated acceleration. A few isolated zero
samples between the marks do not qualify it. An independently
calibrated upper bound \(A\) on the mean of \(|a|/c\) over the
proper interval excludes the flat radial explanation if
\(\log(g_b^-/g_a^+)>A(\Delta s)^+\).
For \(b>a>0\) the rational bound
\(\log(b/a)\ge(b-a)/b\) makes the comparison without numerical
logarithms. The constant/reconstructed bearing and known inertial
receiver matter. Relative transverse inertial motion can produce
Doppler drift as the line of sight changes, and an accelerating
receiver can also change the measured frequency. Do not apply
this radial acceleration bound to an unqualified bearing or an
unqualified receiver.

In the booked positive control the receiver samples its marks one
time unit apart, \(e^H=11/10\), the initial redshift is \(1/10\), and
the fixed source period on its own clock is \(2/3\). The first three
inverse frequencies give \(11/10\) as the growth factor. Both
descriptions predict the fourth inverse frequency \(3777/5000\).
The fourth clock report is not used to set the three-point fit.
For the last two marks, allow additive \(10^{-4}\) error on each
observed \(g\) and source proper interval \([22/25,9/10]\).
The exact minimum mean acceleration required of any such flat
radial explanation is bounded below by \(119/10197\), in inverse
clock-time units. It exceeds the separately specified sensor
upper bound \(1/100\). The expanding freely comoving reference
has zero local proper acceleration and passes that sensor arm.
The constructed flat foil fails it even while passing every
frequency and clock comparison. The program verifies the
rational upper/lower discrimination and checks the illustrative
analytic clock logs against independent numerical quadrature.

## A second clock-only check allows arbitrary inertial bearings

The flat inertial alternative has a sharper test if the emitter
also shares each mark's proper emission stamp. Both clocks need
calibrated time units, not synchronized zeros. Put \(s=v=0\) at
their own first mark. In the central receiver's inertial frame,
an arbitrarily directed inertial emitter has elapsed coordinate
time \(\gamma s\) and position \(\mathbf r_0+\mathbf p s\), where
\(\gamma^2-\lVert\mathbf p\rVert^2=1\), \(\gamma\ge1\).
Its direct light path obeys
\((v-t_0-\gamma s)^2=\lVert\mathbf r_0+\mathbf p s\rVert^2\).
The first mark fixes \(t_0^2=\lVert\mathbf r_0\rVert^2\).
The remaining three marks must obey the conic identity

\[
v_i^2+s_i^2 = 2\gamma s_i v_i + 2t_0 v_i - \beta s_i,
\qquad
\beta=2(\gamma t_0-\mathbf r_0\cdot\mathbf p).
\]

This gives three linear equations for \((\gamma,t_0,\beta)\).
They use only the paired timestamps. They do not receive the
carrier frequency, source coordinate position, or bearings. On
the booked weak-contrast control the exact interval calculation,
allowing simultaneous errors of \(5\,10^{-8}\) on each proper
stamp difference, gives \(0.98019<\gamma<0.99594\). The
subunit Lorentz factor rejects any two straight inertial
worldlines on flat spacetime, even a transverse flyby.
A larger-contrast fixture with \(H\Delta v=\log 2\) and
initial redshift \(1/4\) admits stamp errors of \(10^{-4}\)
and still gives \(0.57411<\gamma<0.84409\). These tolerances
describe analytic controls, not current native clock precision.
The program uses rational interval Cramer's rule and an
enclosed positive log series to make both decisions. It also
recovers \(\gamma=5/4\) exactly from a true flat transverse
flyby control. Thus the rule does not misclassify a changing
line of sight as non-flat for that inertial preparation.

This additional test is useful when a source sends its own local
emission stamps anyway. It eliminates flat inertial kinematics
without a separate bearing resolution requirement, conditional
on prompt propagation and a known inertial central frame in the
flat hypothesis. It does not eliminate the accelerated flat
control above. A carrier can also pass this test in a different
curved geometry. It is a held model discrimination, not a
same-horizon proof.

## A held horizon prediction on a proved continuation

Once a freely comoving beacon has its rate and first redshift
inferred by its shared comparisons, the **continued constant-\(H\)**
branch also predicts a latest possible emission. No synchronized
zeros are needed. With \(s_0,v_0\) the two local first marks and
\(z_0>0\) the redshift there, the radial flight equation gives

\[
e^{-H(s-s_0)}
=\frac{e^{-H(v-v_0)}+z_0}{1+z_0}.
\]

Thus the predicted deadline on the emitter's clock is
\(s_\infty-s_0=\log[(1+z_0)/z_0]/H\). Tag one source emission
before and one after that deadline. The before-mark has a finite
predicted central reading, and any authenticated after-mark arrival
would falsify the continuation. In the exact fixture \(z_0=1/10\),
the dimensionless source stamp \(e^{-H(s-s_0)}=1/5\) predicts a
receiver stamp \(e^{-H(v-v_0)}=3/25\); the later source stamp
\(1/12<1/11\) cannot be received on this branch.

Silence in a finite central log cannot prove indefinite
non-arrival or the physical area of that boundary. The value is
useful for falsification or for checking that a separately proved
duration or capacity theorem attaches to the *same* observer
horizon, not for extracting that attachment from a few clock reads.
[Finite-prefix and continuation distinction](../../OBSERVER_FUTURE.md)

## Native and Level 202 scope

The extra record is a spatially grounded local motion check.
It belongs at the emitting observer, on the same proper-clock
interval and independently of the inferred drift. Use both
free-probe and deliberately forced or carried controls on the same
clock. Matching the programmed cadence does not constitute this
motion check. The hand, prompt line, angular reference and
acceleration response would all have to be qualified before calling
the four marks a shared vacuum rate. An independent same-horizon
identification is still what transports the amplitude or
capacity result to Level 202.
[Conditional physical capacity chain](../../fixed_capacity/README.md)

~~~sh
python3 -B -O -W error -m model.candidate_laws.reciprocal_seam.openwave.row_28.emitting_beacon.alternate.relativistic_foil --verify
~~~
