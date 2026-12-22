# Can the ports sustain a gapped excitation?

On four complete spheres an observer can remove one fermion from
a filled band. The missing occupation travels. Observers at other
homes can predict the deficit using a separate calibration. The
calculation also gives the minimum cost of changing the number by
one, including the possibility of rearranging every local counter.

This version of [Paired Seam](../README.md) changes the interaction.
A [density penalty alone](../wilson/README.md#can-a-density-penalty-sustain-the-massive-preparation)
failed a stationarity test. Here each home can trade a cost for a
signed response of its twelve ports. The choice of response is
dynamical. Two ordered sectors minimize the energy. The [controlled
preparation](#preparing-the-ordered-sector) reaches either sector
with a bounded error. It needs reservoirs and matched gates. The
closed law alone cannot cool a random initialization into either sector.

The [dynamical link comparison](gauged/README.md) keeps these ports and
counters. It tests whether ordering and a measurable energy cost survive
when each hop must pay into a fluctuating electric field.

The results are finite operator inequalities and calculated means.
Run them with the repository dependencies.

~~~sh
python -m model.candidate_laws.paired_seam.polarization
python -B -W error -m pytest -q model/candidate_laws/paired_seam/polarization
~~~

The [report](__main__.py) gives the input digests, controls, bounds,
occupation contrasts and held-out comparisons. The wiring comes from
[complete spheres](../../common/preparations.json) in
release `20261203-electric-seams-v1`, seed 2026120113. The law uses
fresh preparations. These are neither archive readings nor Collider
runs.

## 1 · What is supplied

Give each home a neutral counter $q_x=-3,\ldots,3$. Its seven labels
represent a signed sum with range set by the three gateways. There
is one basis vector per sum. This extra register is a design choice.
Each home also carries the exterior algebra of twenty fermion modes,
with five components times two parities times two spins. Each occupied
mode carries its own spin.

Use the twelve [booked port generators](../../common/cell.py)
$H_p$. With $X,Y,Z$ the parity matrices, a port costs $q_x^2$
and couples $q_x$ to the occupation difference on $X$ weighted
by $H_p^2$. The [port sum](../cell.py) $K=\sum_p H_p^2$ gives
strength $g=4$ on three colour components and $g=6$ on two weak
components. The corresponding multiplicities are $d_g=3,2$.
All twelve global currents commute with the sum. This construction
has global symmetry and no dynamical gauge links.

Use $T=\bar a D$, the [v6 Wilson operator](../wilson/geometry.py)
with all contacts and zero bare mass, scaled by the mean arc on
that sphere. This declares the generator unit and uses the supplied
geometry. Let $Q$ repeat $q_x$ on both spins, and let $J$ denote
second quantization. The [law](law.py) in a counter basis has terms

$$
 B_g(q)=Z\otimes T + g X\otimes Q,\qquad
 H=c\sum_x q_x^2+\sum_g\sum_{i=1}^{d_g}J_{gi}(B_g(q))
     +\sum_{xy} L_{xy}.
$$

The middle sum runs over both blocks and their copies. The primary
cost is $c=12$. Count each link once with $A_{xy}=q_x-q_y$ and

$$
 L_{xy}=2 A_{xy}(I+|u\rangle\langle u|) A_{xy},
 \qquad |u\rangle=\tfrac17\sum_{a,b=-3}^{3}|a,b\rangle .
$$

Both ends pay for disagreement. The rank-one part mixes unequal
pairs and preserves the simultaneous reversal $q\mapsto-q$ and
parity conjugation by $Z$. Every uniform profile decouples exactly.
The law contains no one-body term proportional to $X$ alone.
We chose the counter range, exchange convention, cost and contact
normalization while investigating finite selection bounds. The
resulting scales depend on those choices. No measured particle mass
enters the calculation.

## Which counter wins?

The [selection test](selection.py) tries every uniform magnitude
$r=0,1,2,3$ against **all** profiles. Write $v$ for the largest
diagonal of $T^2$, $v_0$ for the smallest and $b$ for its largest
absolute row sum. The following bounds only need these three
numbers and the contact cycles.

In each profile $Y$ anticommutes with $B=B_g(q)$. The lowest
fermion energy per copy, allowing every occupation, is therefore
$-\mathrm{tr}|B|/2$. Half filling realizes it. For the uniform
reference $r>0$ put $A=I\otimes\sqrt{T^2+g^2r^2}$. Expanding a
square under the trace gives the exact difference

$$
 \frac{\mathrm{tr}(A-|B|)}2 =
 -\frac14\mathrm{tr}[(B^2-A^2)A^{-1}]
 +\frac14\mathrm{tr}[(|B|-A)^2A^{-1}].
$$

In the first term the commutator with $Q$ disappears under the parity
trace. The diagonal entries of the inverse square root lie between
$1/\sqrt{v+g^2r^2}$ by convexity and $1/(gr)$ by positivity of
$T^2$. In the second term bound $A^{-1}$ below by
$I/\sqrt{b+g^2r^2}$. On each basis vector $e_i$, use
$\|(|B|-A)e_i\|\ge|\|B e_i\|-\|A e_i\||$. The absolute difference
decreases as $(T^2)_{ii}$ increases. The four spin and parity
vectors at a home cancel the factor four.

Thus a home of magnitude $z\ne r$ raises the total lower bound by

$$
 (c-C)(z^2-r^2) +
 \sum_g d_g\frac{(\sqrt{v+g^2z^2}-\sqrt{v+g^2r^2})^2}
                      {\sqrt{b+g^2r^2}},
$$

where $C=\sum_g d_g g^2/\sqrt{v+g^2r^2}$ for $z<r$ and
$C=\sum_g d_g g/r$ for $z>r$. For $r=0$ the trace norm triangle
inequality instead gives $cz^2-2z\sum_g d_g g$.
The bounds add over homes. They apply as operator inequalities
before adding the contacts. The contacts dominate the diagonal
cost $2\sum_{xy}(q_x-q_y)^2$, so coherent counter mixtures obey
the same lower bound averaged over profiles.

| Level | Homes | Minimum increase for a changed magnitude | Selected magnitude |
| ---: | ---: | ---: | ---: |
| 1 | 80 | 7.882 | 2 |
| 2 | 320 | 6.840 | 2 |
| 3 | 1,280 | 4.436 | 2 |
| 4 | 5,120 | 1.224 | 2 |

Increases are rounded down. The proof leaves the two uniform signs
tied. The filled negative bands there attain the bound. The
[tests](test_selection.py) independently enumerate all 2,401 profiles
of a four-home example, vary the home frames and test a cost where the
bound is inconclusive.

### Could the charge cost be lower in a different profile?

Each edge belongs to two simple cycles meeting only on that edge.
The code checks this on the connected graph. Any cut containing
one edge must cross both cycles again on distinct edges. A nonconstant
profile therefore costs at least six in contacts. A profile containing
both signs and no zero costs at least 24 by cutting on sign.

In a uniform minimizing profile the cost of adding or removing one
fermion in block $g$ is

$$
 E_g=\sqrt{g^2r^2+\min_l\lambda_l(T)^2}\le\sqrt{g^2r^2+v_0}.
$$

To undercut this, a different constant magnitude must pay its
margin at every home. A nonconstant profile with a zero pays at
least six plus the zero margin. A nonconstant profile of one
strict sign pays at least six and one changed magnitude. It also
pays at least $g$ for a number change in that block. Indeed
$\{B_g,X\otimes I\}=2g I\otimes Q$ forces every eigenvalue to
have modulus at least $g$ when all $q_x$ share one strict sign.
Extra particle-hole pairs cannot reduce the cost.

All four comparisons exceed the displayed upper bound for both
blocks on all four primary spheres. This proves the formula even
with the counter motion allowed. The least margin at level 4
uses a zero cost increase above 6.887 or a nonzero magnitude
increase above 1.224. In the weak block the corresponding
competitors cost at least 12.887 and 13.224 against an upper
bound below 12.220. The conclusion concerns changing a block
number. Neutral excitations can cost less.

Changing just $c$ to 60 selects zero. Changing it to 8 selects
magnitude three. In the second control the code reports where it
cannot exclude lower charged competitors. The contact term and
alphabet are unchanged. Uniform sectors are invariant for **every**
magnitude. With maximally mixed counters the weight on the two
winning profiles is $2/7^n$ for $n$ homes and never grows in
closed evolution. Minimum energy alone cannot establish that the
observers inhabit those sectors.

## 2a · What the observers can weigh

Give observer 0 an independent two-state conversion clock with
generator $4Z+X$ on the clock bit. Use a fresh ground preparation
and clock for each setting. In one batch swap a local fermion mode
with an occupied reservoir mode. In the other use an empty reservoir.
Include the reservoir in the charge balance. Each receiver counts
the opposite parity outcome along the launch axis. Subtract the
two mean counts, then sum over receivers and final spins. Repeat
with both launch spins in equal proportions.

Resetting a mode $f$ removes the same cross correlations in both
batches. The initial one-body density matrices differ by
$|f\rangle\langle f|$ exactly. The counter stays uniform, so this
difference propagates by the one-body unitary even above the filled
sea. The [calculation](experiment.py) uses the difference directly.
A [separate check](test_readout.py) resets and evolves both full
one-body matrices and subtracts the receiving counts.

Repeat for three perpendicular parity axes. The [tilted detector
formula](../wilson/README.md#a-tilted-detector-can-report-a-coupling-at-zero)
gives the half sum of their contrasts after $j$ gates,

$$
 p_j=\sum_l w_l\sin^2(j s E_l),\qquad
 E_l^2=\lambda_l^2+M^2,\quad M=gr .
$$

Indeed the squared projections of a unit vector on the three axes
sum to one. The weights are the kinetic spectral probabilities of
the spin-averaged launch. On fresh copies clear every counter to
zero by swapping with blank registers. Retain the old material
preparation. This removes the shift while preserving the launch
weights and kinetic generator. The apparatus supplies the resets,
counter access and work. A fixed inserted term unaffected by clearing
would give equal second moments.

The [reader](readout.py) receives the six traces and their errors.
Each trace includes the local clock flip rates. The third and sixth
clock rates measure $s$ on the first rising arc of the third reading.
The two batches may use different gate lengths. On each, the
[positive series](../wilson/README.md#reading-the-coupling-without-diagonalizing-the-sphere)
bounds $\sum_l w_l E_l^2$ after dividing out $s^2$. Subtraction
gives $M^2$. The instrument requires $s E_l<\pi/2$, checked by a
row sum at the source. It uses no signs, counter labels or eigenvalues
in the inversion. A change of transport during clearing could mimic
a shift.

To bound the finite addition cost, put $C_j=1-2p_j$ in the cleared
batch. These are averages of $\cos(j\theta_l)$ with
$\theta_l=2s|\lambda_l|$. Take $F(\theta)$ with Fourier coefficients
proportional to $N+1-|j|$ for $|j|\le N$ and zero otherwise. The
coefficients of $F^2$ are their convolution $b_j$, normalized to
sum to one. The ratio

$$
 \frac{\sum_j b_j C_{|j+1|}}{\sum_j b_j C_{|j|}}
 =\frac{\langle F^2\cos\theta\rangle}{\langle F^2\rangle}
 \le\cos(2s\min_l|\lambda_l|)
$$

gives an upper bound on the lowest frequency even if that line is
dark at the launcher. Use $N=24$ for 49 readings. A common absolute
error $\delta$ on the three contrasts gives at most $3\delta$ on
each filtered sum. Lower the numerator and raise the denominator
accordingly. Reject an unresolved denominator. Apply the inverse
cosine and combine with the shift. On a branch where the charged
competitors are unresolved this last step only bounds the uniform
sector.

| Level | Colour addition or removal | Weak addition or removal |
| ---: | ---: | ---: |
| 1 | 7.9997 to 8.0207 | 11.9996 to 12.0140 |
| 2 | 7.9997 to 8.0191 | 11.9996 to 12.0129 |
| 3 | 7.9997 to 8.0187 | 11.9996 to 12.0127 |
| 4 | 7.9996 to 8.0164 | 11.9996 to 12.0111 |

The intervals use 16 active readings at $s=0.045$ and 49 cleared
readings at $s=0.10$, with different detector orientations. The
simultaneous error allowance is $10^{-7}$ on each clock mean and
each **aggregate** contrast. This is a sensitivity calculation.
Counting noise in a sea can be much larger. One paired difference
ranges from $-2n$ to $2n$. For $k$ independent pairs per setting
a conservative simultaneous radius for $m$ such means at risk
$\alpha$ is $4n\sqrt{\log(2m/\alpha)/(2k)}$. The calculation does
not assume independence of the homes within a pair.

### A new removal after calibration

At home 0 choose port 0's weak line and attempt to remove one
fermion. Choose spin and $Y$ parity uniformly. The two Kraus
operators for a mode $f$ are $c_f$ and $1-n_f$. The negative
projector $P$ satisfies $Y P Y=I-P$, so success has probability
one half on each choice. On success the occupied subspace loses
$P f/\sqrt{1/2}$. Failure replaces that direction by $2Pf-f$.
The [release calculation](hole.py) reports both deficits relative
to the undisturbed sea. Their sums over homes are one and zero
respectively. The conditional signal already has tails at release.

Freeze the calibrated weak shift and repeat the reference gate
80 times without clearing. Each forecast uses the supplied $T$
and the two measured intervals. With $E=\sqrt{T^2+M^2}$ the
negative projector evolves as $e^{i s E}P$. Here $s$ is the total
advance. Summing the four launch projectors and tracing parity
gives a quarter of the sum of squared spin matrix norms from the
launcher to each receiver for the three kernels

$$
 e^{i s E},\qquad e^{i s E}T/E,\qquad e^{i s E}M/E .
$$

For interval radii $\Delta M,\Delta s$ the normalized joint removal
vector changes by at most
$\sqrt2[(s_{\max}+1/(4M_{\min}))\Delta M+\|E_{\rm mid}\|\Delta s]$.
This uses the unitary difference bound and the projector derivative
$|\lambda|/[2(\lambda^2+M^2)]\le1/(4M)$. Twice this error bounds
any receiver probability. The source separately propagates the
full parity matrix, using the inverse square root series for the
initial projector.

| Level | Receiver | Initial deficit | Forecast | Calculated deficit |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 12 | 0.00000221 | 0.0300 to 0.0464 | 0.03818 |
| 2 | 48 | 0.00000447 | 0.0384 to 0.0552 | 0.04681 |

The receiver follows gateway zero then the next positive gateway
after the return contact. The [checks](test_hole.py) include the
first receiver, the launcher and the entire distribution. These
are held-out preparations on the same operator. The transport
matrix is an input to the forecast.

### Which charge did that hole carry?

Let $P_p$ be the weak projector in the booked port $p$.
The analyzer $Q_p=(-I_3/3)\oplus P_p$ belongs to the twelve-current
span. A successful removal in port 0's line has total charge change
$-\mathrm{tr}(P_p P_0)$ in the mean. It reads $-1$ on axis 0
and zero on axis 3. Both analyzers commute with the Hamiltonian,
and a common weak rotation leaves all transport and energy data
invariant. Selecting an electromagnetic direction requires another
physical comparison.

The result gives a stable one-hole sector in a declared finite law.
Within a uniform sector each block evolves freely, so a single
hole cannot decay. This protection also suppresses scattering.
The shift ratio $12/8$ reflects the two port weights. Both shifts
are large on the scale of a contact and remain fixed in these units
as the spheres grow. There is no independently calibrated proper
time, normal-depth propagation or conversion to laboratory mass
here. The data do not identify an electron.

## Preparing the ordered sector

The [open preparation](prepare.py) starts with contacts disabled.
Each home records its counter and the occupations in the $X$ basis.
These measurements commute with the isolated home energy. For any
input the lowest energy obtainable at each signed label is

$$
 c q^2-2|q|\sum_g d_g g.
$$

Filling the two negative slots in each component attains it.
Enumeration gives $q=\pm2$ at energy $-48$. This choice uses
only the local terms. The procedure checks separately that the
winning magnitude agrees with the interacting bound.

Reuse the sealed [v5 ballots](https://github.com/FloatingPragma/observer-patch-holography/blob/archive-reciprocal-seam-final-2026-12-18/model/candidate_laws/reciprocal_seam_v5/SPEC.md#instruments)
on the fully connected carrier. Forward the highest ballot seen and
its origin through all three gateways. After $j$ message rounds
each home knows the maximum in its $j$-contact neighbourhood,
by induction. Agree on the sign of the winning home's initial
counter, taking positive on a tie at zero. Only classical reports
are copied. The calculation uses complete wiring even where a v5
contact would abstain. Message depth measures delivery, never duration.

Set each counter to the agreed minimizer and exchange its four slots
per component with a locally prepared half-filled reservoir. The
reservoir supplies the two low slots. It receives the old occupations,
so it gains $N_{xi}-2$ particles of each component $i$ at home $x$.
Keep the measurement record. The change in active energy is the
sum of $-48$ minus the recorded input energy at each home. The
report includes a deterministic stress input using each ballot
modulo seven minus three and its low twenty bits in component,
parity and spin order. These are test words. The reset proof covers
all input words. The work of preparing the reservoirs and storing
the records is outside the account.

### Turning on transport

Turning on the counter comparisons costs zero on a uniform profile.
Ramp the hopping from zero to $T$ in $N=16384$ gates. At gate $j$
use $jT/N$ for one calibrated reference interval $h$. This requires
one repeatable gate shared by the preparation, with
$0<h\sqrt{m^2+b}\le\pi/2$ and $m=gr$. Independent timing noise
would require another estimate. The zero-counter calibration only
needs the local resets, since the occupation subtraction cancels
the common background. It need not assume a prepared ground state.

For each kinetic eigenvalue $\lambda$ the occupied spinor follows
the successive matrices $mX+(j/N)\lambda Z$, up to a common sign
convention. Put $E_j=\sqrt{m^2+(j\lambda/N)^2}$,
$u=\sqrt b/m$ and $D=\arctan(u)/2$. The successive eigenbasis
rotations have fixed sign and decreasing magnitudes
$\delta_j=\tfrac12|\arctan(j\lambda/(Nm))-\arctan((j-1)\lambda/(Nm))|$.
Their sum is at most $D$ and $\delta_1\le u/(2N)$.

Remove the accumulated dynamical phases. Write $a_j,b_j$ for
the lower and upper amplitudes in that basis. Each step is a
two-component rotation with diagonal $\cos\delta_j$ and off-diagonal
magnitude $\sin\delta_j$ carrying relative phase
$\phi_{j-1}=2h\sum_{k<j} E_k$ up to conjugation and a constant sign.
In particular $\sum|a_j-a_{j-1}|\le D$ by the rotation norm. Starting
with $b_0=0$, the diagonal increments of $b$ total at most
$\sum\delta_j^2/2\le u D/(4N)$ in modulus. In the off-diagonal sum use

$$
 \sin\delta_j\,e^{i\phi_{j-1}}
 = f_j(e^{i\phi_j}-e^{i\phi_{j-1}}),\qquad
 f_j=\frac{\sin\delta_j}{2}(-1-i\cot(hE_j)).
$$

Both coordinate magnitudes decrease, so the total variation of
$f_j$ is at most $\sqrt2|f_1|$. Summation by parts against
$a_{j-1}$ costs two endpoints, this variation and at most
$D|f_1|$ from changes of $a$. Since $|f_1|\le u/(4N\sin(hm))$,
the final upper amplitude and the projector error are bounded by

$$
 \epsilon_g=\frac{u}{4N}\left(
   \frac{2+\sqrt2+D}{\sin(hm)}+D\right).
$$

There are $2nd_g$ occupied lines per block. The probability outside
the final ground space is at most $\sum_g2nd_g\epsilon_g^2$.
Each line contributes $m-E_N+2E_N|b_N|^2$ to the active energy
change. The code bounds the first difference using
$-\lambda^2/(E_N+m)$ and the excess using the amplitude bound.
By contrast a sudden switch misses a line with probability
$\lambda^2/[2E_N(E_N+m)]$. The success probability for the Slater
determinant is the product over lines, bounded by the exponential
of minus the sum of those miss probabilities.

| Level | Ballot origin | Message depth | Weight outside ground space at most | Log success at most for a sudden switch |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 67 | 11 | 0.00000131 | −13.66 |
| 2 | 171 | 22 | 0.00000700 | −52.72 |
| 3 | 171 | 42 | 0.00004874 | −189.85 |
| 4 | 1690 | 86 | 0.00035014 | −640.69 |

### Effect on the withheld reading

The reset contrast above is exact on this background. For removal
compare with an unperturbed copy of **the same ramp** at the same
delay. Individual launch probabilities can change. Their average
stays one half because each kinetic line still has a rank-one
occupied projector on parity. The normalized joint vector of
successful removals changes by at most $\sqrt2\,\epsilon_6$.
Any receiver probability therefore changes by at most
$2\sqrt2\,\epsilon_6$, below 0.00014 on all four levels.
The [gate checks](test_prepare.py) compare the recurrence with
direct two-level exponentials. Propagating the finite preparation
gives 0.03818008 at home 12 and 0.04681228 at home 48, both inside
the preceding forecast intervals. This preparation supplies a
finite apparatus for the comparison. Autonomous cooling and the
origin of its common clock remain open.
