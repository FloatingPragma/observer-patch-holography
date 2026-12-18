# Paired Seam

Observers 0 and 16 can read two hands on one contact. One hand compares two
neutral pairs. The other counts how often the observers get opposite signs.
Together they give a clock reading and a cost of separating the two signs.
Observers on a pentagon and a hexagon can test that cost without fitting it again.
In the [version with local conversion](#counting-pairs) the same comparison
uses only occupation counts and gives the creation cost of two held signs.
The [local clock comparisons](local_clock/README.md) test what a remote
observer can recover. In a separate ordered version of the law, a third
home separates the imbalance cost from the electric cost. A fourth home
tests the result.
The [path with a prepared field](flux_path/README.md) tests what holds
the opposite signs together in the continuous law. It gives a charge
separation threshold and a local frequency test, with a counterexample
to stability across matter sectors.
The [Wilson comparison](wilson/README.md) puts a conversion clock
on the spin transport used by the archived Reciprocal Seam v6. It tests recovery
of a supplied parity coupling and checks a proposed interaction
on a four-component cell.
The [port polarization law](polarization/README.md) replaces the
supplied coupling with a neutral register at each home. On four
spheres the observers can weigh an added fermion or a missing one
in a prepared ground sector. The choice of electromagnetic axis
and preparation from a random start remain open.
The [cyclic link extension](polarization/gauged/README.md) tests
the signed charge and the persistence of a moving deficit.
In the [neutral release](polarization/gauged/BALANCED.md) all four
deficits can move. Two neutral sectors isolate the weak contribution
to the energy cost without a stationary charge at the source.
In the [three-clock comparison](polarization/gauged/timing/README.md)
the fifth component times the release. Each home changes its own
appointment. The three clocks can run at different rates.
The [electric cost comparison](polarization/gauged/lapse/README.md)
tests a change to the interaction that lets the neutral clock
respond to a charged source.
In the [local energy experiment](polarization/gauged/energy/README.md)
three clocks separate four contributions to the source even at
fixed flux. A second detector compares this reading with the
frequencies and spin information that survive release.
The [local settling rule](polarization/gauged/energy/settling/README.md)
starts the clocks from one changed home. In a
[five-home test](polarization/gauged/energy/settling/movement/ring/README.md)
the observers predict how often a vacancy will match its launch
preparation two contacts away. Routing the compensating flux
differently can suppress this match. The comparisons monitor the
surroundings throughout the release.
The [field interaction](polarization/gauged/energy/field_clocks/README.md)
lets the observers predict a pulse in both directions.
[Two spinning probes](polarization/gauged/energy/field_clocks/signal/HANDS.md)
resolve an interval with its duration withheld. In a separate
[charged comparison](polarization/gauged/energy/field_clocks/signal/SPECTRUM.md)
the neutral readings predict a spectral line. Letting both
spins turn distinguishes electric transport from a global
charge label.

Paired Seam is under investigation. The reference law is
[Unison Arc](../unison/round_screen/README.md). These measurements apply only to Paired Seam.
The results below are finite implications and calculated outcome probabilities.
The preparations, detector settings and common start and stop of each batch
are supplied. The clock reads a phase. Identifying that phase with proper
time and a separation cost with a particle's rest energy are open problems.

## Reproduce the comparisons

From the repository root with its Python dependencies installed, run

~~~sh
python -m model.candidate_laws.paired_seam
python -B -m pytest -q -W error model/candidate_laws/paired_seam
~~~

The first command prints the inputs, probabilities, inferred rates and
precision tests. It uses only the wiring of the small spheres in
[the deposited preparations](../reciprocal_seam_v5/preparations.json).
The seed is 2026120113 in release `20261203-electric-seams-v1`.
The level 1 input has SHA-256
`7d8e08e1537ba838aebe0c90dc107acd0b1048e784758bcff4c1a42f4b3c0a1e`.
The loader checks the digest on each level. The calculations use neither
archived detector outcomes nor a Collider run of this law. In this first
command the complete spheres at levels 1 through 4 enter only the
wiring and odd-cycle checks. Each linked experiment gives its own command.

## 1 · Substrate

Each home uses the [twelve signed port responses](../reciprocal_seam_v5/base/cell.py)
$H_p=P_p\oplus(-Q_p)$ of the [gauge paper](../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex).
Take two sums. The cost $K=\sum_p H_p^2$ has weights 4 and 6 on the colour
and weak blocks. The charge $Y_6=\frac12\sum_p H_p$ has weights 2 and $-3$.
Indeed the sums of the two sets of rank-one projectors are scalar by the
port rotations and have trace twelve in dimensions three and two. The choice
to charge the squared response once per home is part of this law.

Each block $r$ carries its own spin doublet on each component, giving
$g_C=6$ and $g_W=4$. A home has fermionic modes $a$ on this ten-dimensional
space and $b$ on its dual. Use the exterior algebra of all twenty modes.
This assigns a spin index to each occupied mode and leaves the empty home
invariant. It costs a second set of modes. It supplies the spin representation
and exchange sign. It gives no identification of these modes with observed
fermions.

On an oriented contact $x\to y$ keep a field $e$ modulo 13, represented
by $-6,\ldots,6$. Its other end reports $-e$. The shift $S$ raises $e$ by
one. The divergence at each home equals $\sum_r q_r(N_{a,r}-N_{b,r})$
modulo 13. Compare two rules. The centre rule takes $q_r=Y_{6,r}$. The
repair rule takes $q_r=1$ in both blocks and keeps all twelve currents
global. This finite cyclic field tests one part of gauging. The group
$G_{60}$ of the gauge paper has continuous components and cannot serve
as a finite list of link values.

Let $T_{yx,r}=V_{yx,r}S_{xy}^{-q_r}$, with a unitary frame change $V$ within
a block. For the dual use $\bar T=\bar V S^{q_r}$, the inverse field shift
and the conjugate frame. The tested sectors use identity frames. On a
closed face $f$, $W_f$ raises the field along its perimeter by one with
the orientation of each link. Write $D_x=N_{a,x}-N_{b,x}$. In port units
the generator is

$$
\begin{aligned}
H={}&\sum_{x,r}K_r(N_{a,xr}+N_{b,xr})+\frac U2\sum_xD_x^2\\
 &+J\sum_{xy,r}\left(-a_{yr}^\dagger T_{yx,r}a_{xr}
             +b_{yr}^\dagger\bar T_{yx,r}b_{xr}+\mathrm{h.c.}\right)\\
 &+\frac{\kappa}{2}\sum_e e^2+
 \lambda\sum_f\left(1-\frac{W_f+W_f^\dagger}{2}\right).
\end{aligned}
$$

Count each enrolled link once. Set $J=U=\kappa=\lambda=1$ for the primary
comparison. These are declared choices. A hop changes just its own link by
the negative transported charge. A loop leaves every divergence fixed.
Every term therefore respects Gauss's law. The imbalance penalty favours
neutrality. In contrast, a uniform $(N_x-\bar n)^2$ penalty summed over
homes is the scalar $1-2\bar n+|\mathcal V|\bar n^2$ on the entire
one-carrier sector. Its coefficient cannot change a reading confined to
that sector.

### Why use opposite signs

Define $B_{xr}^\dagger=\sum_i a_{xri}^\dagger b_{xri}^\dagger$ and
$\eta_r^\dagger=\sum_x B_{xr}^\dagger$. Each pair is a singlet under
a frame and its dual. The following identity holds on every occupation
sector, also with a moving field.

$$
[H,\eta_r^\dagger]=2K_r\eta_r^\dagger .
$$

Indeed $D_x$ and all field operators commute with local pair creation.
On a link the $a$ hop from $x$ and the reverse $b$ hop from $y$ create
the same separated pair with the same shift of the link. The fermion
anticommutation rules put both products in $a^\dagger b^\dagger$ order.
Their coefficients cancel. The other two hops cancel in the reverse
direction. Only the two home costs remain. This uses the
[eta pairing construction](https://arxiv.org/abs/2004.13727).

For a profile $f_x B_{xr}^\dagger$ summed over sites the uncancelled
coefficient is proportional to $f_y-f_x$. The only such profile on a
connected graph is constant if all links must cancel. Equal hopping signs
would require $f_y=-f_x$. A pentagon forces every coefficient to vanish.
This rules out that clock construction on a complete sphere with equal
signs. It leaves other clocks open. A position-dependent cost also breaks
the common eigenfrequency unless it is constant on the connected component.

## 2a · What the two observers read

Prepare a single block singlet with one $a$ and one $b$ at specified
homes, with the corresponding electric field. Apply the same rotation
$R=\exp[\frac\pi4\sum_r(\eta_r^\dagger-\eta_r)]$ across the preparation.
The common phase of the pairs can be averaged uniformly. All reported
effects conserve total number. This gives a preparation on a coherent
background of pairs. Take separate copies for each detector setting.

The observers read $D_x$ at every home. The outcomes are $+1,-1$ at the
two ends when separated and zero everywhere when together. In particular
the zero report cannot locate a neutral pair. The rotation leaves these
readings unchanged. To read the clock at $x$, put
$F=B_{xW}^\dagger B_{xC}/(g_Wg_C)$. The two binary detectors have mean
operators $F+F^\dagger$ and $(F-F^\dagger)/i$. Each is an average of
exchanges of individual pairs with norm at most one, so $(I\pm O)/2$
are valid effects. The detector must mix the two singlets. The twelve
block-preserving pulses alone cannot implement that comparison.

Let $s$ parameterize the source calculation $e^{-isH}$. The commutator
moves $R$ through it with phases $e^{-2iK_rs}$. In the unrotated
one-pair state let $m_x$ be the expected number of carriers at $x$ in
the prepared block $r$. For one mode, rotating $a^\dagger b^\dagger$
back gives $(a^\dagger b^\dagger-ba+1-n_a-n_b)/2$ at zero phase.
The number-changing terms have zero expectation in each block. Hence

$$
 (P_{X+}-1/2)+i(P_{Y+}-1/2)
 =\langle F\rangle=\frac{1-m_x/g_r}{4}\exp(i\theta),\qquad
 \theta=2(K_W-K_C)s .
$$

Even two carriers leave positive visibility. The reader receives only
the two frequencies. Changing visibility leaves its angle unchanged.
This exact reduction explains why the [finite calculation](sector.py)
uses only two positions and one cut flux. On a path the cut flux is zero.
On a face the two positions and that flux fix all other fields by Gauss.
The rotation handles the remaining occupations. The formula applies to
this preparation and the opposite signs in $H$.

### Calibrate on one contact

Enrol only contact 0 to 16. Use path indices 0 and 1 and write
$|xy\rangle$ for $a$ at $x$ and $b$ at $y$. Set
$L=(|00\rangle-|11\rangle)/\sqrt2$ and
$A=(|01\rangle-|10\rangle)/\sqrt2$. With the common cost $2K_r$
removed the two-state generator in that order is

$$
 \begin{pmatrix}0&2J\\2J&D_r\end{pmatrix},\qquad
 D_r=U+\kappa q_r^2/2,\qquad \Omega_r=\sqrt{D_r^2+16J^2}.
$$

Prepare $L$ and $(L+zA)/\sqrt2$ for $z=1,-1,i,-i$ before rotating.
Measure the probability of separation $p,p_+,p_-,p_i,p_{-i}$.
With $u=4J/\Omega_r$, $v=D_r/\Omega_r$ and $\alpha=\Omega_r s$,
exponentiating the matrix gives

$$
 p=u^2\sin^2(\alpha/2),\quad p_+-p_-=2uv\sin^2(\alpha/2),
 \quad p_{-i}-p_i=u\sin\alpha .
$$

Thus $D_r/J=2(p_+-p_-)/p$. The last contrast gives the sign of
$\sin\alpha$. The [reader](reader.py) divides the recovered angle by
the port hand to obtain $\Omega_r$ per clock radian. Calibration needs
$0<\theta<\pi$ and $0<\alpha<2\pi$, positive hopping and a resolved
transfer. The supplied short exposure is 0.30.

| Rule | Colour cost per radian | Weak cost per radian | What the two costs determine |
| --- | ---: | ---: | --- |
| Centre | 0.75 | 1.375 | $U$ and $\kappa$ each give 0.25 per radian |
| Repair | 0.375 | 0.375 | Only $U+\kappa/2$ enters this contact |

For the repair rule $(U,\kappa)=(1,1)$ and $(0,3)$ tie on every such
contact reading. For the centre rule the difference of the two costs
isolates the field contribution. A split costs two terms $U/2$ and a
field term. Adding $c\sum_{xr}(N_{a,xr}+N_{b,xr})$ changes every energy
relative to the empty sector while leaving every recorded probability
unchanged. Even the pair comparison cancels this common offset. These
readings establish a separation energy only.

### Test a different apparatus

Keep the inferred centre costs and hopping. Declare $\lambda/J=1$ and
start the cut at zero. Enrol one whole ring instead of one link. Prepare
the singlet at home 0 before rotation. Give the predictor only the
receiver's angle, block, calibration and oriented ring. Withhold every
signed endpoint report. A separate calculation at source exposure 0.67
gives the following probabilities for all signs to vanish.

| Owners in order | Clock owner | Colour | Weak |
| --- | ---: | ---: | ---: |
| 0, 16, 12, 8, 4 | 16 | 0.478651 | 0.790363 |
| 0, 3, 1, 18, 19, 16 | 3 | 0.478249 | 0.790708 |

The forecast and source use the same generator. This checks transport
of calibration across apparatuses. The full distributions agree within
$10^{-11}$ in total variation. Switching to the repair charge at fixed
coefficients moves them by 0.135 to 0.449. Changing the cut or dropping
the loop also changes the readings. These alternatives are predictions
for a future comparison. No measured world data choose a rule here.

[One independent check](test_fermions.py) constructs all 4,096 occupations
of a two-home restriction, including a complex frame, and reads the two
observables directly. [Another](test_law.py) enumerates all $13^5$
electric configurations on the pentagon and diagonalizes the allowed
weak pair sector without solving for the cut.

## 2b · Clock agreement and its boundary

The two ends can share signs by encoding $D_x+1$ in the existing
[home journal](../reciprocal_seam_v5/base/journal.py) on a separate
reporting pass with all links enrolled. The test checks both recovered
lists for every pentagon endpoint pair. Journal depth supplies no duration.

The seam oscillations give two comparisons independent of the local
pair detector after calibration. Their rates per clock radian are
$5/4$ and $\sqrt{185}/8$. With exact probabilities the weak rate is
irrational, so no nonzero whole turn leaves both hands unchanged.
Finite resolution requires a window. The [clock comparison](clock.py)
keeps a conservative cover of intervals on which the local and material
hands can agree.

Calibrate at home 0 and read the later comparisons at 16. For a test
exposure of 11.57 the later hand advances 46.28 radians. Centre an
error box on the calculated probabilities with radius
$\sqrt{\log(2\cdot28/0.01)/(2N)}$. This is the simultaneous Hoeffding
design for 28 frequencies with $N$ independent releases per setting.
In a sixteen-turn window six intervals survive for $N=10^6$ and one
for $N=10^7$, from 46.2755 to 46.2845. These are precision examples,
without sampled trials. Shifting only the weak preparation by a full
turn fools the local hand. The exact material records reject the mixed
events. Two later alternatives survive in the finer error box.

## Counting pairs

The first detector needs a phase comparison between two singlets. It
also misses a common change to their energy. A separate version of the
law lets an empty mode turn into a neutral pair and back. The observers
can then count occupations. This version adds one real amplitude $\rho$
and uses the same $J,U,\kappa,\lambda$ and centre charges as above.
Choose $\rho=1$. The common offset $c$ is zero except in the control.

$$
 H'=H+cN+\rho\sum_r(\eta_r^\dagger+\eta_r).
$$

This term preserves charge, fermion parity and all local imbalances.
It changes total number. In particular this is a physical choice of
generator and detector together. Write $H_0$ for $H$ without the port
cost. By the commutator above, $H_0$ commutes with the conversion and
the number in each block. The evolution therefore factors exactly.
The signs evolve as before. In each mode the two even occupations have
generator

$$
 \begin{pmatrix}0&\rho\\ \rho&2(K_r+c)\end{pmatrix}
$$

and each odd occupation has energy $K_r+c$. The local change of basis
that diagonalizes this matrix also leaves $H_0$ unchanged. Its two even
energies are $K_r+c\pm\epsilon_r$, with
$\epsilon_r=\sqrt{(K_r+c)^2+\rho^2}$. The occupation detector distinguishes
the two choices of basis. A detector rotated with the generator would
erase that distinction.

### A clock without a special initial state

The [inventory comparison](inventory.py) removes the empty preparation
for the clock itself. Enrol a closed panel of $n$ homes. No material
crosses its boundary. All homes in the panel use the same local costs
and conversion amplitude. At the two agreed events, measure the total
occupation $N_r$ of one block by summing the local counts. Use the same
uninterrupted exposure on the panel. Centre each sum at $ng_r$ and
call the two results $X$ and $Y$. The first measurement is sharp.
For every initial density operator,

$$
 \mathbb E[Y\mid X=x] =
 x\left(1-2\frac{\rho^2}{\epsilon_r^2}\sin^2(\epsilon_r s)\right).
$$

Indeed $H_0$ commutes with the total number and the uniform rotation.
On the two even levels the centred number has values $-1,1$. Evolution
multiplies its diagonal by the factor above and adds only pair creation
and annihilation terms. The two odd levels contribute zero. After the
first measurement the total is sharp, so the added terms have zero
expectation even with entanglement within that total. Summing proves
the identity. Thus $(1-\mathbb E[XY]/\mathbb E[X^2])/2$ gives the
same hand as starting empty. Keep every trial. If the denominator
is unresolved, the reader declines to infer a phase. For finite counts
it bounds both moments after scaling the tags to $[-1,1]$.

For example, take one complete contact as the patch, the tracial
reference on its kinematic space, and Gauss support as the only
constraint. Relative entropy to this reference is a constant minus
entropy. The uniform mixture on the allowed subspace uniquely maximizes
entropy there. This is a finite A3 example for that patch and reference.
Both marginal count distributions are stationary. Their correlation
changes. The [direct check](test_inventory.py) includes every allowed
initial occupation word of the two-home restriction. The comparison
does not choose a reference for a whole sphere or provide the two
agreed events. A first count on an open part of the panel lacks the
cancellation of boundary currents.

### Two readings without a phase detector

On contact 0 to 16, put a local pair at 0 in one block $r$ and leave
the other block $t$ empty throughout the preparation. Home 16 counts
occupations in $t$, the spectator. Divide by the number of modes, or
read one uniformly chosen mode. Both homes count separated signs in
$r$. Use fresh batches with one uninterrupted exposure and twice that
exposure. The source chooses 0.20 for the first. Neither value enters
the [reader](conversion.py).

The spectator starts empty and the other block cannot change its
clock. The local pair is half in $L$ and half in the symmetric
combination that cannot separate. Thus

$$
 P_{\rm occupied}(s)=\frac{\rho^2}{\epsilon_t^2}\sin^2(\epsilon_t s),
 \qquad
 P_{\rm apart}(s)=\frac12\left(\frac{4J}{\Omega_r}\right)^2
 \sin^2(\Omega_r s/2).
$$

For either reading $p=A\sin^2 x$ and $p'=A\sin^2(2x)$ give
$\cos^2x=p'/(4p)$. On the first rising arc $0<x<\pi/2$ this fixes
$x$ and $A$. The spectator fixes $\epsilon_t/\rho$ and $\rho s$.
The other reading then fixes $J/\rho$ and $D_r/\rho$ for positive
costs. Swap the blocks and repeat. The two values of $D_r$ separate
the imbalance and field contributions. This protocol needs equal
repeats and a bound on the first exposure. It has no sensitivity to
the sign of $K_r+c$.

As a control, changing $c$ from zero to one half moves the colour
occupation at the first stop from 0.031717 to 0.029876. The weak
separation probability stays at 0.068403. With $\rho=0$ the two
offsets tie and the reader refuses a clock. With conversion, a
spectator count at the next owner on either ring predicts the signed
distribution at exposure 0.22 using the same rising arc. The
[independent occupation check](test_conversion.py) evolves the
coupled fermions directly with and without the offset.

### Cost of holding two opposite signs

Turn off hopping while retaining the electric link and local conversion.
Compare the lowest energy in the sector with every mode even to the
lowest energy with one specified mode odd at each end, with opposite
signs in block $r$. Each odd mode costs $\epsilon_r$ relative to
its lower even level. Each end adds $U/2$ and the link adds
$\kappa q_r^2/2$. This gives the following differences in units of
$\rho$, inferred from the open contact and checked by diagonalizing the
two sectors with hopping off.

| Block | One end excluding the field | Both ends including the field |
| --- | ---: | ---: |
| Colour | 4.623106 | 11.246211 |
| Weak | 6.582763 | 17.665525 |

With the same precision design as above for eight frequencies at
$10^7$ releases per setting, the one-end terms lie in the separate
intervals [4.159, 5.083] and [6.101, 7.063]. At $10^6$ the bound
fails to resolve a positive imbalance cost. Only the two-end difference
compares neutral preparations. Splitting it equally after deducting the
link energy uses the symmetry of the declared law. A term proportional
to $\sum_xD_x$ changes the separate signed costs and vanishes on all
these preparations. Releasing a trap can also change the energy.

### Release on a path

The [path comparison](path.py) uses the level 2 wiring, SHA-256
`81382f8608b0123fc68cf1fec7362bd68a2737022b863e8cd95cf8e94ba8cdeb`.
Enrol only the first shortest path in lexicographic order from 0 to
208, the least address farthest from 0. Its 24 homes share their
occupation fractions $y_x$ in block $r$ and the frequencies $d_x$ of
a nonzero sign. Prepare a local pair at 0. Let $p$ be the occupation
fraction that conversion gives an empty block of this type. A singly
occupied mode cannot convert. A doubly occupied mode loses both
carriers with probability $p$. As the transported preparation has
exactly two carriers before the rotation, the records imply

$$
 y_x=p+(1-2p)m_x/(2g_r),\qquad
 p=\frac{g_r\sum_x y_x-1}{24g_r-2},\qquad
 P_{xx}=\frac{m_x-d_x}{2}.
$$

Here $P_{xx}$ is the inferred weight of a pair together at $x$ in
the transported preparation. This is an ensemble inference. A single
zero sign gives no position. The total occupation and the spectator
mean fix two clock fringes without revealing the spatial profile.
Intersect both sets of possible times in $0\le\rho s\le25$. For the
calculated probabilities at $\rho s=20$ there is one intersection.
With errors of $10^{-5}$ on calibration and reading frequencies the
outer cover keeps four intervals. At $10^{-6}$ it keeps one. The
location comparison works even when the clock is ambiguous.

| Block | Together anywhere | Together at least eight contacts from 0 | Lower bound there with frequency errors 0.001 |
| --- | ---: | ---: | ---: |
| Colour | 0.799231 | 0.594077 | 0.4191 |
| Weak | 0.906094 | 0.512181 | 0.4481 |

The bound takes the largest compatible $p$ and $d_x$ and the smallest
$y_x$ for each home, clipping each lower bound at zero. This works
because $y_x\le 1/2$ here. The trapped control gives zero remote
weight. The ideal forecast from the contact calibration, path and
two total readings agrees with every $P_{xx}$ to $10^{-10}$. No
simulator tag links one detection to the next.

### A stable band in the number response

For these open paths one can also predict a spectrum. The claim is
for one neutral pair in the rotated basis, at zero exterior field,
with the stated centre charges and unit coefficients. The Gauss
constraint gives the potential $U+\kappa q_r^2 l/2$ at separation
$l>0$ contacts and zero together. Remove the common pair energy
$2\epsilon_r$. All vectors supported on the $n$ coincident positions
have expectation zero. On their orthogonal complement the row at
separation one has at most two hops within the complement. Rows
at larger separation have at most four. The diagonal minus the sum
of absolute off-diagonal entries is therefore at least

$$
 \delta_r=\min(U+\kappa q_r^2/2-2J,\ U+\kappa q_r^2-4J).
$$

This is 1 for colour and 3.5 for weak. The variational principle puts
the lowest $n$ levels at or below zero and the rest at or above
$\delta_r$ for every path length. The lower band is invariant under
this generator. Every normalized vector in it has
$U\Pr(l>0)+\kappa q_r^2\langle l\rangle/2\le4J$ since the hopping
norm is at most $4J$. The local release need not lie wholly in that
band. Extra open gateways or mobile screening charges change the
argument.

To see these levels, make a separate preparation with each mode
in its lower even level. The product is an eigenvector $G$ since
the common rotation commutes with the hopping and imbalance terms.
On the path the empty rotated sector is lowest, as each rotated
carrier costs at least $\epsilon_r-2J>0$ before the nonnegative
imbalance and link terms. Write $Z_x$ for the active occupation
number minus its mean in $G$. On this preparation $Z_x$ creates
the normalized coincident singlet times $-\sqrt{g_r}\rho/\epsilon_r$,
up to the choice of phase. With $h$ the reduced path matrix this gives

$$
 \langle G| Z_y(s)Z_x |G\rangle =
 \frac{g_r\rho^2}{\epsilon_r^2} e^{-2i\epsilon_r s}
 \langle yy|e^{-ish}|xx\rangle .
$$

The derivative of the mean number at $y$ after a phase pulse
$e^{-i\alpha N_x}$ at zero pulse strength gives twice the imaginary
part. There are harmonics only from $-2g_r$ to $2g_r$, so
$4g_r+1$ equally spaced pulse angles suffice to compute the derivative
by finite Fourier inversion. The [occupation test](test_path.py)
checks this identity directly for a one-mode colour probe on two homes.
The lowest pair line has nonzero weight at 0. Multiplying each basis
vector by $(-1)^b$ for dual position $b$ makes every path hop negative.
Connectivity then gives a lowest vector with no zero entry.

For the 24-home path the lowest predicted lines are 6.372802 and
10.918026 in conversion units. They differ from the trapped costs.
They belong to the response of the neutral pair. No individual free
charge, continuum momentum or three-dimensional dispersion has been
inferred from them.

## What carries over

The finite carrier and signed currents address part of A1. The dual
frame, reciprocal fields and shared alphabet give the specified A2
comparisons. The tracial example covers one constrained patch.
Extending A3 to an overlapping cover requires a compatible reference
and a joint minimizer there. The prepared rotation and common exposures
do not establish this. The law has no inherited score from v5.

A physical clock requires independent moving instruments and light returns
on matched events. A common prepared stop and a readable angle give no
such identification. A particle assignment needs persistence, spin,
exchange and dispersion on the same records. The
[normal translation argument](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex)
needs two independent spectral readings. A lower edge $M$ alone leaves
their weights and cross correlation free. For a free massive scalar the
required weights are $1/k$ and $k$ with zero cross term, where
$k=\sqrt{E^2-|p|^2-M^2}$. Only with those inputs does $dE/k=dk/E$
give the two depth directions. Neither that spectrum nor a common proper
geometry follows from the clock calculation.
