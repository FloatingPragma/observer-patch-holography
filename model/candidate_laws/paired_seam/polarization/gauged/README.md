# Can an observer distinguish a charged response from a global one?

Observer 0 can distinguish all thirteen signed couplings to a cyclic
link with a phase at home and a comparison across one contact. Both
signs have the same energy cost. A separate local reading distinguishes
the two orientations of the ordered medium. Neither test needs the
ground state or a reference carrying the unknown charge.

The [port polarization law](../README.md) selects the same two ordered
sectors on all four complete spheres even after the links become
dynamical. This holds for **all nonnegative electric and magnetic
strengths** specified below. In the ground preparation a neutral pulse
has a measurable energy response without any external charge. A
different transfer to a stationary reference gives a bound for one
number change. The two experiments ask different questions.

The [motion test](MOTION.md) then prepares the field, changes the two
field prices and releases a missing occupation. It gives a persistent
energy band and predicts what two other homes can read on each sphere.
The [neutral release](BALANCED.md) removes the stationary charge and
tests whether the two kinds of deficit must travel together.
The [three-clock comparison](timing/README.md) withholds the
local tick lengths and the delays. A neutral fifth component
times the release without carrying any link charge.
This clock is blind to charged sources in the uniform sector.
The [source comparison](lapse/README.md) changes the matter
interaction and tests which local rates observers can recover.

These are finite implications and calculated probabilities. The
[report](__main__.py) gives the SHA-256 of each wiring archive from
[release 20261203-electric-seams-v1](../../../reciprocal_seam_v5/preparations.json),
seed 2026120113. It separates whole-sphere bounds from exact reductions
on one contact and a pentagon. All preparations are new. No archived
detector or Collider run measured this law.

~~~sh
python -m model.candidate_laws.paired_seam.polarization.gauged
python -B -W error -m pytest -q model/candidate_laws/paired_seam/polarization/gauged
~~~

## 1 · What the link carries

Keep the seven signed counters, twenty local matter modes, twelve port
responses, counter costs and contact repair. The [extension](law.py)
gives each oriented contact $x\to y$ a register $a\in\mathbb Z_{13}$.
Write $\alpha=2\pi/13$, $U|a\rangle=e^{i\alpha a}|a\rangle$ and
$S|a\rangle=|a+1\rangle$. The electric basis has wavefunctions
$e^{i\alpha a E}/\sqrt{13}$. Thus $U$ raises $E$ by one. Multiply
the block of $T$ taking $x$ to $y$ by $U^p$ and the reverse by its
adjoint phase. Add the field terms

$$
 \kappa F\sum_e(1-\cos\alpha E_e)
 +\beta\sum_f(1-\cos(\alpha\,\mathrm{curl}_f a)),
 \qquad F=[2(1-\cos\alpha)]^{-1}.
$$

Use the oriented corner loops. The first electric step costs
$\kappa/2$. This cyclic price matters for the proof. In the connection
basis the electric heat kernel is entrywise nonnegative by the
exponential series in $S+S^\dagger$. A centred quadratic price on
the same cycle fails this [check](test_history.py).

| Link assignment | Three colour components | Two weak components |
| --- | --- | --- |
| Global control | 0, 0, 0 | 0, 0 |
| Centre of the port algebra | 2, 2, 2 | −3, −3 |
| Declared electric axis | −1, −1, −1 | 3, 0 |

Only the middle assignment uses the [port sum](../../cell.py).
The last chooses a weak basis and breaks the global rotations mixing
its two components. These are three constructions. The finite cyclic
group, coefficients and charge normalization are inputs. Gauging the
centre leaves the other currents global. It does not gauge all twelve.

At each home impose incoming minus outgoing flux equal modulo 13 to
$\sum_i p_i(n_{xi}-2)$ plus any local reference charge. Here $n_{xi}$
counts both spins and parities. Each hop preserves this equality.
Equivalently average over $a_{xy}\mapsto a_{xy}+\theta_y-\theta_x$
and the matter phase $e^{i\alpha\sum_x\theta_x Q_x}$ with $Q_x$ the
declared charge. The spin transport, magnetic cost and charge
conjugation have [independent checks](test_gauge.py).

For the one-number comparison alone, give the launch home a
stationary reference with 26 rungs, parity $(-1)^k$ and charge $pk$.
Start at zero. Its shifts $R^\pm$ have no energy cost. With a single
matter addition use $k=-1$ and with a removal use $k=1$. The sum
of flux divergences vanishes, so omitting the compensation generally
makes the proposed sector empty. All statements about one number
change include this specified source.

## Why a fluctuating field cannot remove the threshold

Fix a counter profile for now. Take an imaginary length $s$ for
a trace, unrelated to an observer clock. Split the field and matter
exponentials into short steps, insert connection bases and close
with the gauge average. Every path has a nonnegative field weight.
At fixed connection each of the five components contributes an
exterior trace. Its one-body product is

$$
 P=W e^{-\Delta B_N}\cdots e^{-\Delta B_1},\qquad
 B_j=Z\otimes T_j+gX\otimes Q,\qquad
 W_{xx}=e^{i\alpha p\theta_x} I,\qquad N\Delta=s.
$$

Here $Q$ repeats the local counter on each spin and $g$ is 4 or 6.
The coefficient of $z^k$ in $\det(1+zP)$ is the trace at number $k$,
by exterior multiplication. Half filling is $h=2n$ for $n$ homes.

Suppose all counters have one strict sign and magnitude at least $r$.
Choose that sign of $X$. During a step the derivative of
$\langle u,Xu\rangle$ is at most $-2gr\|u\|^2$. The twist preserves
this form. For an eigenvector of $P$ its initial and final values
therefore have the same strict sign. A positive value decays at
least as fast as $e^{-2grs}$. A negative value grows in magnitude
at least as fast as $e^{2grs}$. Thus every eigenvalue has modulus
at most $e^{-grs}$ or at least $e^{grs}$.

Since $P^\dagger YP=Y$, the roots pair as $\lambda,1/\bar\lambda$.
There are $h$ large roots. Their product has phase
$D=\prod_x e^{2i\alpha p\theta_x}$. Indeed $\det P=D^2$ fixes it up
to sign. Continuously turning off hopping preserves the split and
gives the stated sign at zero hopping. The background charge cancels
$D$. After removing $z^h$ and the product of large roots, the remaining
polynomial is

$$
 \prod_{\lambda\ \mathrm{large}}(1+z^{-1}/\lambda)(1+z/\bar\lambda).
$$

Its constant coefficient is a sum of squares at least one.
Coefficient $d$ has modulus at most $4^h e^{-|d|grs}$. A reference
adds only a unit phase. Apply the triangle inequality before summing
paths and take the product limit at fixed $s$. Then let $s$ grow at
fixed sphere size. The finite trace picks the minimum energy. Relative
to half filling without a reference the cost of offsets $d_i$ is at
least $\sum_i |d_i|g_i r$. In particular the grand trace has the same
ground energy as half filling in a strict one-sign profile. The
[two-step test](test_history.py) sums every gauge-fixed history and
compares every number coefficient with a separate flux-basis trace.

## Can a different counter profile cost less?

The following comparison avoids an electric error proportional to
the size of the sphere. It compares grand traces with the **same**
fluctuating links on each path. The number-restricted trace with
a fixed reference is bounded by the grand trace with that reference
by positivity on the projected Hilbert space. We can bound the latter
by dropping its reference phase once the matter determinant is
nonnegative.

Use an even number $N$ of steps. On time columns let $S_t$ shift
forward one step with $-W$ on wrapping. The centred derivative
$D_t=(2/\Delta)(1-S_t)(1+S_t)^{-1}$ is skew Hermitian. The inverse
exists because the group has odd order. Multiply $D_t+B$ on the
left by $X$. The resulting matrix is

$$
 A+gQ,\qquad A=XD_t+XZ T,\qquad A^\dagger=-A,\quad ZA=-AZ,
$$

where $T$ is block diagonal in the steps. This discretization gives
the required grand trace in the product limit. To see the normalization,
multiply on the right by $1+S_t$ before taking the determinant.
Writing $\delta=\Delta/2$ and $C_j=(1+\delta B_j)^{-1}(1-\delta B_j)$,
block elimination gives

$$
 \det(A+gQ)=
 \frac{(2/\Delta)^{2hN}}{\det(1+W)}
 \prod_j\det(1+\delta B_j)\,
 \det(1+W C_N\cdots C_1).
$$

The determinant of the left multiplier $X$ is one on the even mesh.
After background cancellation $\det(1+W)/D$ is positive. Its value
does not depend on the profile. For sufficiently small steps the
local factors are positive and their product tends to one since
$\mathrm{tr}\,B_j=0$. Each $C_j$ agrees with the exponential through
second order. At fixed finite size all step errors are uniform in the
connections. Equivalently use the scalar factor times the exterior
action of $C_j$ as the matter step. Its first derivative gives the
same generator. This justifies taking the limit after the path sum.

All principal minors of $A$ are nonnegative. They vanish unless
both parity blocks have equal size, in which case they are squared
moduli of determinants. Expand in the diagonal entries of $gQ$.
Replacing $q_x$ by $|q_x|$ can only increase the absolute determinant.
For positive magnitudes $m=g|Q|$ the real part of the inverse, in
the Hermitian sense, is

$$
 \operatorname{Re}(m+A)^{-1}=(m+A^\dagger m^{-1}A)^{-1}.
$$

Increase all current minima together. At a minimum $\mu$ of $m$,
the derivative of the log determinant in one diagonal mass is the
corresponding inverse diagonal. Compress the positive operator
inside the last inverse to one home, spin and parity over all time
steps. Compression before inversion gives a lower bound for the
compressed inverse by the Schur complement. Use $m^{-1}\le I/\mu$.
Average the two parity compressions before inverting, using convexity
of inversion on positive matrices. In the average the cross terms
of $D_t+T$ and $D_t-T$ cancel. The transport norm squared on this
column is at most $v=\max_i (T^2)_{ii}$ independently of the link
phases. Thus the average derivative summed over the steps is at least

$$
 \sum_\nu \frac{\mu}{\mu^2+v+[(2/\Delta)\tan(\nu\Delta/2)]^2},
$$

where $e^{i\nu\Delta}$ ranges over the twisted shift eigenvalues
in the principal interval. Take the mesh limit first. The summands
are bounded by their counterparts with $\nu^2$ in the denominator.
After division by $s$ the large-$s$ limit is the frequency integral
$\mu/(2\sqrt{\mu^2+v})$, independent of the twist. The estimates
hold for each path. There are finitely many twists. Integration
from zero follows by continuity of the finite determinant comparison
and the bounded frequency sums for $v>0$.

Clip magnitudes above $r$ first. Changing magnitude $z>r$ to $r$
changes the matter energy by at most $2g(z-r)$ per component and
home, by the local occupation range. Raise the remaining minima
to $r$ using the integral just obtained with two spins and two
parities. Including the counter cost, each changed home has a
lower bound on its excess over the uniform ground energy,

$$
 12(z^2-r^2) +
 \begin{cases}
 2\sum_i(\sqrt{v+g_i^2 r^2}-\sqrt{v+g_i^2 z^2}), & z<r,\\
 -2\sum_i g_i(z-r), & z>r .
 \end{cases}
$$

The sums run over five components. The sign comparison and minimum
bound concern matter plus field at fixed counters. Restore contact
repair by retaining its diagonal lower bound and dropping only the
positive mixing term. The [cut argument](../README.md#could-the-charge-cost-be-lower-in-a-different-profile)
then applies to arbitrary superpositions. For a strict one-sign
competitor the number bound also applies with its own minimum
magnitude. No step replaces the quantum links by a minimizing
classical connection.

| Level | Minimum per changed magnitude | Other profiles, neutral | Other profiles, one weak change | Upper cost of that change at any home |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 8.529 | 14.529 | 20.529 | 12.306 |
| 2 | 7.592 | 13.592 | 19.592 | 12.403 |
| 3 | 5.376 | 11.376 | 17.376 | 12.662 |
| 4 | 2.291 | 8.291 | 14.291 | 13.102 |

Lower bounds round down and upper bounds round up. The only winning
profiles are the two uniform signs of $r=2$. Both signs remain
invariant. Ground-vector uniqueness and cooling are separate questions.
The [finite differences](test_history.py) test the determinant,
sign and derivative bounds on three meshes. A separate [diagonalization](test_gauge.py)
checks all 49 signed profiles on a reduced contact at three prices.

## 2a · What observer 0 reads on an ordered preparation

Use a fresh conversion bit with generator $4Z+X$ at home 0. Between
launch and comparison its minus-$Y$ probability starting in $+Z$ is
$1/2+\sin(2\sqrt{17}t)/(2\sqrt{17})$. The [reader](echo.py) inverts
it on the supplied first rising arc. All comparisons use matched
gates of this instrument. The report uses $\kappa=\beta=1$ for
readout forecasts. Durations are in local conversion units. The
phase standards, synchronized controls across a contact and work to
prepare the counters are supplied.

For a single mode $i$ let $v_i=(T^2)_{ii}$, $M=gq$ in a uniform
sector and $\delta O=i[H,O]$. A creation operator differentiates
to $i$ times creation in column $i$ of $B$. The coefficients commute
in the connection basis. The canonical anticommutators give norm
$\sqrt{w_i}$ with $w_i=M^2+v_i$. The same norm holds for a normalized
Majorana combination of that operator and its adjoint. A second
derivative has norm bounded by

$$
 L_i=\|(T^2+M_{\max}^2)e_i\|
    +4F\kappa\sum_{j\ \mathrm{off\ home}}|T_{ji}|.
$$

The first part comes from $B^2$. There are no triangles or squares
on the checked graphs. Two-step entries use a backtrack, one common
phase on a direct contact, or one two-contact path. Thus their moduli
are independent of the phases. For the other part each link price
has spectral width at most $2F\kappa$. Sum both creation and removal
terms in the commutator. Magnetic multiplication commutes with the
column. The code uses $M_{\max}=18$, enough for all uniform profiles.

### Two readings with no charged reference

At home 0 occupy the positive $Z$ parity in both spins. At all
other homes occupy the negative parity. Do this for each component,
with all fluxes zero. This is locally neutral. For the launch spin
measure minus $Y$ on the two parity modes, assigning a fair coin
to empty and double outcomes. Its probability is
$1/2+Mt$ to within $(L_i+w_i)t^2$. Indeed the first derivative
uses only the parity exchange. Twice differentiating the bilinear
$c_+^\dagger c_-$ bounds the second derivative by $2(L_i+w_i)$.
This signed slope would reverse with the counter orientation.

For the second reading let $O=1-2n_i$ and have the neighbour $y$
on gateway zero compare the oriented shift
$V=S_{0y}\exp(i\alpha l N_y)$ for each signed residue $l$. Here
$N_y$ is the receiving number of the chosen component. Neither gate
requires the charge label. Interfere four histories with equal
amplitudes and the displayed signs. With $U_t$ forward evolution,
the selected output probability is $\|D\psi\|^2/16$ for

$$
 D=(OU_t-U_tO)VU_t-U_tV(OU_t-U_tO).
$$

Factor out $U_t$ on both sides. The middle becomes
$(O(t)-O)V - V(O-O(-t))$. Its leading term is
$t[\delta O,V]$ with norm error at most $2(L_i+w_i)t^2$ since $O$
is a product of two Majoranas up to phase. No arm runs backwards.

Conjugation by $V$ changes only the relevant hop in $\delta O$,
multiplying the forward term by $e^{i\alpha(p-l)}$. Write $k$ for
the norm of that contact column. The commutator squared in norm
is $16k^2\sin^2(\pi(p-l)/13)$ times the projector onto different
occupations of $i$ and the normalized receiving mode. The link
phase cancels from this projector. It starts at one. On $U_t\psi$
it is at least $1-2bt^2$, with $b=M_{\max}^2+\max_i\sum_j|(T^2)_{ij}|$.
Indeed a wrong occupation in either mode has amplitude at most
$t\sqrt b$ by integrating its creation or annihilation derivative.

The [tests](test_contact.py) recover all thirteen residues at gate
0.00015 on a cut contact. Filling the receiver too leaves the answers
tied at the tested precision. On the full spheres the guaranteed
separation between the matching and every wrong output exceeds
four times an absolute probability error of $10^{-10}$. This covers
both displaced centres and the intervals the decoder assigns. With
that error and a gate of 0.0001 the signed slope resolves 8 from
12 and from their negatives. These are demanding absolute errors,
with no claim to have collected the corresponding counts. A zero
residue alone cannot distinguish a neutral component from the global
control. All residues are relative to the chosen orientation and
unit of the shift.

### What changes when a reference stays behind?

At a chosen home apply the even exchange
$O=c_i^\dagger R^-+R^+c_i$ in a tensor ordering with the reference
last and commuting shift matrices. It preserves total parity and
charge. Its derivative satisfies $(\delta O)^\dagger\delta O=w_i I$
by the same column identity. Apply $O$ to the half-filled ground
state. Its root mean squared energy change is $\sqrt{w_i}$. Hence
at least one sign costs at most this much. Both signs have the
same minimum. On the full spin transport
$\sigma_x\overline{T(a)}\sigma_x=-T(-a)$ by the two spin entries
of each Wilson block. Particle-hole exchange with $Z\otimes\sigma_x$,
inverting links and reference, therefore preserves the traceless
matter generator and both field costs while reversing every excess
number. This proves the upper bound in the table. Minimizing over
reference homes gives $\sqrt{M^2+\min_i v_i}$.

The two orders $OU_t,U_tO$ give a difference-port probability $P$.
For any preparation within the same uniform sector,

$$
 w_i t^2-L_i^2t^4/12\le 4P\le w_i t^2.
$$

Integrate the velocity $\delta O(u)\psi$ of constant squared norm
$w_i$. The difference between the upper bound and the squared
displacement is half the double integral of its squared velocity
difference, bounded by $L_i^2(u-v)^2$. Repeat after clearing the
counters to zero at unchanged transport. Subtract the two second
moments and take the square root. At gate 0.001 the report bounds
the recovered $|M|$ to within 0.002 on every sphere with the stated
clock and count errors. A change of transport during clearing would
confound this test. The sharp mixing estimate is distinct from the
interval for the energy of an actual transfer.

### An independent energy signal with no external charge

Now supply a ground preparation of known orientation. At home 0
use one spin and one mode per chosen component. For an addition
choose its positive local exchange eigenmode, for a removal its
negative one. Apply an even product $J$ of these creation and removal
operators with zero net link charge. Distinct components must have
separately conserved numbers. The [pulse](neutral.py) is a contraction.
Record success and failure with operators $J$ and
$\sqrt{1-J^\dagger J}$. The controller supplies work and the coherent
even pulse, including any global number reference. There is no
stationary source in Gauss's law.

Write $m_i=|M_i|$ and $v_*=v_i$ for the common spin column. The
wrong occupation before a pulse has probability at most
$\epsilon_i=v_* /(4m_i^2)$. For instance annihilating the positive
mode on a ground vector gives a vector on which $H-E_0+m_i$ has
norm action at most $\sqrt{v_*}$ by the commutator. Its sector
with the compensating reference costs at least $m_i$. The same
argument creates in the negative mode. The local reference used
in this inequality has zero cost and is absent from the pulse.

Consequently success has probability $P\ge P_*=1-\sum_i\epsilon_i$.
The conditional mean energy increase obeys

$$
 \Omega=\sum_i m_i\ \le\ \langle H-E_0\rangle_J\
 \le\ \Omega+\frac{1}{P_*}\sum_i\frac{v_*}{2m_i}.
$$

The lower bound holds on the entire final spectral support because
the pulse preserves the uniform profile and changes each chosen
number once. For the upper bound commute $H$ through the product.
Each kinetic remainder acts in the opposite parity of the same
component. In $\langle J^\dagger[H,J]\rangle$ move that remainder
past its own adjoint pulse factor by anticommutation. The other
components contribute commuting occupation projections. One factor
then acts on the wrong occupation, bounding the term by
$\sqrt{v_*}\sqrt{\epsilon_i}$. Divide by the success probability.

Interfere success at launch with success at readout on two equal
arms. Both have probability $P$. The two quadratures give the
conditional overlap $\langle e^{-it(H-E_0)}\rangle_J$. Its distance
from $e^{-it\Omega}$ is at most $t$ times the upper bound on the
excess over $\Omega$, by spectral averaging. At the first quarter
turn on the level 1 wiring the observer has the following predictions.

| Pulse | Assignment | Success at least | Mean energy | Distance from $-i$ at most |
| --- | --- | ---: | ---: | ---: |
| Add one colour and remove another | All three | 0.948 | 16 to 16.876 | 0.086 |
| Add one weak component and remove the other | Centre or global | 0.976 | 24 to 24.567 | 0.038 |
| Add all three colours and the charged weak component | Electric or global | 0.910 | 36 to 37.671 | 0.073 |

A weak pair of this kind would violate the constraint on the electric
axis. The four-component pulse instead balances $-1-1-1+3=0$.
The level 4 bounds are wider. The [direct pulse calculation](test_contact.py)
uses two copies of a single spin projection on the open contact and
checks the entire final spectral distribution at three prices.

## What the smaller calculations test

The [independent solver](contact.py) keeps every Fock word of one
component on the level 1 contact $0\to16$ with both spins. It retains
the on-site Wilson terms and cuts the other hops. A second reduction
keeps only the first spin around $0,16,12,8,4$. Both change the law.
On the cycle each word has thirteen closing fluxes $f$. After including
the reference at 0 when needed, Gauss fixes
$E_i=f-\sum_{j=0}^i Q_j$ along the oriented path. Hops include the
fermion sign and shift just their own link. The plaquette shifts $f$.
This gives 256 and 13,312 basis vectors respectively. The uncharged
apparatus settings stay at half filling in the tested component.

At mixing 12 on the open contact the global transfer costs 12.09677.
Coupling either sign of three costs 12.16543. The neutral four-arm
comparison separates the signs even though the costs agree. This
tests a component of the law. It cannot certify transport over a
whole sphere.

## 2b · Remaining comparisons

Three homes can compare their tick lengths by shifting their
appointments. The [comparison](timing/README.md) assumes stable
rates and repeated exposures. A shared range and an independent
proper-time calibration remain open. The [controlled
release](MOTION.md) transfers the earlier motion test in a specified
range of field prices. A field can still bind matter to the stationary
reference over a larger range. The neutral signal can also come from
a bound composite. An independent metric, a test of long-range
separation and a species measurement are still needed before
interpreting any cost as an electron rest energy.

The [local energy interaction](energy/README.md) is a separate
construction on the same registers. It lets three clocks recover
changes of preparation at fixed electric flux. A [release with
both spins](energy/RELEASE.md) tests what reaches the third home.
