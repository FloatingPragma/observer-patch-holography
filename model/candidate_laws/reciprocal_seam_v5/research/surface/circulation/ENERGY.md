# Does the charged threshold survive a finite counter?

[Readers and calibration](README.md) · [Growth theorem](VOLUME.md) ·
[Window protocol](WINDOW_PLAN.md) · [Reflection protocol](REFLECTION_PLAN.md) ·
[Delivery and control](delivery.py) · [Scalar identities](Circulation.lean)

**The reflected counter gives a common threshold of
0.7389511 work units relative to an idle store.**
The electric route matters. Carrying one extra loop
away from the mouth raises the threshold to 2.091017.
The same total stock is present in both arms. Adding
any common price per stock leaves every difference
unchanged. This experiment cannot determine that price.

## Declared coherent apparatus

At each of the [two homes](README.md) use the local
mouth $o$ as reference. Keep one lower on the occupied
cell and vacancies elsewhere. The store holds that
same lower when the receiving cell is idle. Match
the reference charges externally. For each occupied
port $i$ load the first shortest path from $o$ to
$i$. The path fixes a field record, with work
$d(o,i)/2$. Here $d$ counts edges solely for computing
the electrical bill.

An internal exchange on $ij$ takes the occupied port
to the other end, updates the neutral counter, and
restores the chosen electric path. The [full-swap
check](window.py) performs the move, retraces it,
withdraws the old path and reloads the destination.
In the coherent experiment compile the resulting
bijection as an involution $S_e$ for each seam $e$.
It fixes ports off the seam. There is no separate
readable path history, supply tag or active clock
record distinguishing alternative internal routes.
The orthogonal pointer and final electric record
are retained. This requires coherent control of the
return. Recording every internal offer in the
[ordinary experiment](VOLUME.md) would change it.

Use the [exchange and phase units](../../../../reciprocal_seam_v4/dynamics.py)
$g=\pi/4$ and six work units per unit of angular
frequency. Count matched local exposures. On this
apparatus set

$$
H=g\sum_e(I-S_e)+V,\qquad V_i=d(o,i)/12.
$$

There are thirty terms, five active at each port.
The potential is the electric work divided by six.
A neutral upper has $V=0$. Assign no Hamiltonian
to the extra memory. The simultaneous sum, counter,
uniform preparation and reversible route controller
are design inputs beyond the [v5 release](../../../SPEC.md).
Prices below account for that operator and the
gateway. No physical cost for implementing the
control, storing signs or resetting a meter is inferred.

## What changes at the wall?

With no cut, twist each link by the phase of
$q\cdot(A_e,A'_e)$ for a real six-vector $q$.
[The twelve-port matrix](motion.py) at zero is
$H_0=gL+V$, where $L$ is the cell Laplacian.
Its normalized lowest vector $w$ is strictly positive
by connectedness and the negative off-diagonal entries.
The lowest eigenvalue is $E_0=0.1231585101$.
For any graph with one lifted edge over every allowed
neighbour, write $\psi_a=w_i f_a$ over port $i$.
The identity

$$
\langle\psi,(H-E_0)\psi\rangle
=g\sum_{ab} w_i w_j |f_a-f_b|^2
$$

follows by expanding each undirected edge and using
$H_0w=E_0w$. It holds for finitely supported vectors
on an infinite graph as well. If the diagonal is kept
and edges are deleted, extend $f$ by zero outside
the allowed region.

Two [veto rules](boundary.py) illustrate a risk in
carrying this frequency to the bounded chart.

* With the live degree on the diagonal, pair each
  reference vertex to one neighbour. These pairs
  are disjoint because each neighbour has at most
  one inverse edge to that port. On a nontrivial
  component, dropping other positive edge terms
  bounds the frequency below by
  $(2g+v-\sqrt{4g^2+v^2})/2=0.0405622\ldots$,
  with $v=1/12$. An isolated reference is excluded.
* With the full diagonal and zero extension, follow
  each oriented triangle repeatedly. Three steps
  change $Y$ by a vector of length $\sqrt3\phi$.
  Each retained chain has length at most
  $l=3(\lfloor2W/(\sqrt3\phi)\rfloor+1)$.
  The sine modes of a chain with zero ends give
  energy at least $2-2\cos(\pi/(l+1))$ times
  its squared norm. Each edge occurs in two faces,
  each vertex in five. The ground identity then
  raises the lower bound above $E_0$ by at least
  $(5g/2)(\min w/\max w)^2(2-2\cos(\pi/(l+1)))$.
  This gives 0.13945 at width 13 and 0.18418 at 6.5,
  both rounded down.

A repeated face reaches a port with three live
directions after 16 steps at width 13. At exposure
.25 the real return amplitudes under the two rules
are .76581 and .49088. At the origin both are .50408
to five places. The expansion through order
ten centres the generator at $c=5g+1.5v$. The
spectrum lies in $[0,2c]$, so the omitted norm is
at most $(.25c)^{11}/11!$. Counting signs with
$2^{44}$ independent trials per quadrature gives
radius .00000168 including this truncation and
$10^{-10}$ numerical allowance at sampling risk
$10^{-10}$ per sign. The wall is detectable.

## A bijective alternative

[Reflection](reflection.py) adds one bit $\sigma=\pm1$.
For the oriented integer increment $d$ try $k+\sigma d$.
If both cuts hold, move the pointer and retain the bit.
Otherwise keep the pointer and reverse the bit. In
either case complete the physical port exchange.
The opposite edge undoes the change. On a refusal
it tests exactly the same forbidden key. The bit
records direction and has no spatial spin action.

Each connected component covers every port equally
when finite, since traversing a base edge is a bijection
between its two fibres. Write $M$ for the number of
counter states per port. Lifting a port vector by
$(Fu)_a=u_i/\sqrt M$ gives an isometry with
$HF=FH_0$. This proves that **every port prediction
on these lifted preparations** is independent of the
cuts. The ground identity proves that $Fw$ is the
unique lowest mode on the connected component.

Remove the visible cut and keep $W=6.5$ or 13.
[The graph balls grow cubically](VOLUME.md).
A subsequence has boundary divided by volume tending
to zero, since a fixed lower ratio would imply
exponential growth. Trial functions $w$ restricted
to those balls approach $E_0$ in the Rayleigh
quotient by the same identity and bounded degree.
The infinite component has that infimum, with
no square-summable eigenvector there. Equality would
force one constant $f$ throughout. This statement
concerns the bottom of the spectrum. A propagating
particle in infinite volume would also require a
test at resolved momentum.

| Visible radius at width 6.5 | $M$ | Reflected undirected edges | Weight of lowest mode from a sharp launch | Mean square pointer at exposures 1 and 2 |
|---:|---:|---:|---:|---:|
| 1 | 3,570 | 77,460 | .00002591 | .96140, .69129 |
| 1.5 | 11,698 | 192,180 | .00000791 | 1.11012, 1.17912 |
| 2 | 28,082 | 369,780 | .00000329 | 2.10836, 2.67650 |

The sharp launch starts at port 3 with zero pointer
and positive bit. The weight $w_3^2/M$ tends to zero
as the bank grows. Its local release uses the full
sparse operator. Preparing the uniform fibre changes
the experiment. It is essential for the following
high-contrast comparison.

## What did the two receivers weigh?

At radius 1 prepare the equal coherent sum over the
mouth fibre on an idle auxiliary counter. Transfer a
lower from the other home by a controlled full exchange.
Compare the delivered arm with holding the lower at
the sender. With field $f$ oriented from sender to
receiver the gateway gains three. Its independent bill
is $B=((f+3)^2-f^2)/18$. Reversing the direction
requires preparing the stated preload in that direction.
The neutral control has $B=0$. Count each duration
on the active receiver's local exposure clock.

**Phase.** Use the delivered arm for an integer number
of exposures of length $\tau=1/2$. Apply the inverse
gateway operation and compare with idle. Only the
component back at the launch port with the original
records contributes to the interference. Other outcomes
contribute zero contrast and count in the denominator.
For negative signed stops use the complex conjugate
of the positive-stop reading. With
$J\sim\mathrm{Binomial}(384,1/2)-192+12$ the two
mean signs are real and imaginary parts of

$$
\langle o|e^{-12i\tau K}\cos^{384}(\tau K/2)|o\rangle,
\qquad K=H_0+B I/6 .
$$

The expression follows from the binomial theorem and
the isometry. The unknown frequency does not enter
the filter. The complementary eigenvalues lie between
$g(5-\sqrt5)+B/6$ and $10g+3/12+B/6$ by the cell
spectrum and positive bounded potential. Bound the
tail by the larger endpoint value of the absolute
cosine to power 384. For $N=2^{44}$ independent
binary trials per sign the radius of each sample
mean is $\sqrt{2\log(2/\epsilon)/N}$ at
$\epsilon=10^{-10}$. Combine in quadrature after
adding $2\,10^{-11}$ numerical allowance per sign
and add the tail. A complex error disk of radius $h$
about sample $s$ gives angular radius
$\arcsin(h/|s|)$. The uniform port trial bounds
$E_0\le1.5/12$. The longest mean lag of six exposure
units here keeps the phase within the principal branch
including the errors. Multiply by six work units per
frequency, divide by the lag and subtract $B$.

**Energy.** On independent delivered ensembles with
the bridge bill booked separately, apply 192 binary
filters whose pass and fail operators are
$(I\pm e^{-i\tau H})/2$. Keep all failures. The
all-pass probability is .07711225 on charged stock.
The complementary spectral weights are
$|\langle j|o\rangle|^2(1-\cos^{384}(\tau E_j/2))$,
where $j$ indexes the port eigenmodes. This bounds
excited contamination on success by
$\cos^{384}(\tau g(5-\sqrt5)/2)/.077$ using the
same endpoint argument. Switching on the operator
costs $6(5g)=23.56194$ on the sharp port. The mean
energy on failure is 25.46893. Weighting both groups
by their actual probabilities recovers the switch
price. A single successful reading does not price
the preparation of one success.

Measure $d(o,i)/2$ on successes in one ensemble.
In the other choose a uniform seam and test the
minus projector $(I-S_e)/2$. Its probability is
$\sum_{ab}|\psi_a-\psi_b|^2/60$ on the bank.
Multiplication by $60g$ and by six converts this
to the exchange contribution. The sample sizes are
the actual success counts in two independent sets
of $2^{44}$ trials. Conditional on each count $n$,
multiply $\sqrt{\log(2/\epsilon)/(2n)}$ by the
respective ranges $1.5$ and $360g$ and add the two
radii and $10^{-9}$ numerical allowance. The output
is a sampled expectation of the active operator.
No destructive reading is treated as a reversible
withdrawal of the measured energy.

| Receiver | Electric | Exchange | Sum | Phase after removing the bridge, $f=0$ |
|---|---:|---:|---:|---:|
| 0 at port 3 | .7279085 | .0110428 | .7389513 ± .000841 | .7389519 ± .000042 |
| 16 at port 0 | .7279091 | .0110430 | .7389521 ± .000841 | .7389443 ± .000042 |

These are simulated counts generated from the exact
finite ensemble probabilities evaluated numerically.
The bounds are per reading, with at most $2\epsilon$
sampling risk per sum or phase. The allowances are
numerical tolerances, without an interval proof of
matrix exponentiation. The separate readers share
the same Hamiltonian and work conversion. They
cannot independently calibrate that conversion.

At home 0 the gross phases in work units give
.238953, 1.238952 and 2.238961 for $f=-3,0,3$.
Subtracting the measured $-.5,.5,1.5$ agrees within
the individual radii, each below .000134. The neutral
stock gives zero within .000028 on the phase reader.

## Can the energy move with a particle?

For the unrestricted twist the second variation
in any direction $q$ is

$$
2g\min_h\sum_{ij}w_iw_j
\left(q\cdot(A_{ij},A'_{ij})+h_i-h_j\right)^2 .
$$

Expand the ground identity with the edge phase.
The first variation of a normalized ground vector
can be chosen imaginary by conjugation and simplicity.
Writing it as $iw_i h_i$ gives the minimization,
with an irrelevant common phase. All six curvatures
are positive. A zero would make a nonzero combination
of six divergence-free independent columns a gradient.
The slow curvatures along and across the mouth ray
are 1.307625 and 1.306376. The [sign experiment](motion.py)
uses lag 24 and no gateway offset. At pitch .12 the
uniform preparation gives finite differences
$2\Delta E/.12^2$ of 1.30616 and 1.30488 with
radii below .000066. The control bounds spectral
motion by $5g\max_e|q\cdot(A_e,A'_e)|$ and checks
the alias bound on every trial.

On the reflected bank, multiply $Fw$ by
$\exp(i q\cdot X)$. Measure the **mean** energy
increase by the same edge sum. This is a prepared
phase gradient. A pure change of basis on the whole
finite generator would leave all its eigenvalues
unchanged. At the same pitch the longitudinal and
transverse differences for radii 1, 1.5 and 2 are
(.36163, .36194), (.59112, .59164) and
(.73314, .73378). The unrestricted dispersion
cannot be used as the inertia of these preparations.

Finally, on each nonreference port add one closed
triangle disjoint in edges from the selected path.
Retrace its access tail and undo the whole dressing
on withdrawal. The [control](delivery.py) verifies
the integral transfers. Each nonreference potential
in work units rises by exactly 1.5. The counter rule,
charge, port graph and zero at the reference stay
fixed. The threshold rises strictly by the variational
principle since the minimizing vector is positive.
Both roots give 2.091017. Coherent motion and voltage
measurements can distinguish the dressings even though
the recorded fair port probabilities coincide.

Thus cubic growth and a stable finite eigenvalue
are compatible with an apparatus-dependent price.
The comparison supplies no common spatial propagation
law across refinements, no spin or exchange test for
the same moving report, and no stock-changing rest
comparison independent of the controller.

The [uncorrected comparison](FIELD.md) bounds the
minimum over unitary dressings and excludes the
controlled price when each exchange retains its
electric write.
