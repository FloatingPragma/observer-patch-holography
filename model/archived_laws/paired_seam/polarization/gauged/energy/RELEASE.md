# What reaches the far observer?

[Three clocks](README.md) recover the cost of changing a preparation.
After the source is released, two tests separate that cost from
a persistent frequency and from successful transport.

1. Observer 0 sees a mean exchange of 11.998 to 12.002 contact
   units. The same combination of frequencies carrying a majority
   of spectral weight lies between 12.174 and 12.192.
2. On the selected spin channel, observer 12 can recover the
   original all-negative parity word with probability above 0.61.
   Open both spins and the probability of the same spin-up word
   drops below 0.027 throughout the common window. A different appointment
   and a local filter can recover arbitrary superpositions in a
   specified eight-dimensional space.

Both tests concern a neutral four-occupation preparation on the
two contacts $0\to16\to12$. They use the interaction, cuts and
positive counter two of the [clock experiment](README.md).
The fifth occupation is absent during release. The [report](__main__.py)
includes controls with the interaction removed and with global
charges. All numbers are predictions for independent repetitions.

## 1 · What is a spectral measurement here?

Select one spin. At 0 prepare the four $X$ signs $(c,c,c,w)$
with $c,w=\pm1$. Denote this word by $u_{cw}$. The controller
interferes the empty preparation with $u_{cw}$. Both have zero
charge and even parity. This requires a coherent reference for
the difference of four occupations. At home 0 measure the two
quadratures of the product of the four annihilators in the
prepared modes, in reverse creation order. The empty arm stays
empty. In the four-occupation arm only a complete local return
in these modes contributes. The two expectations therefore give

$$
 C_{cw}(t)=\langle u_{cw},e^{-itH}u_{cw}\rangle
$$

relative to the empty arm. A missed return contributes zero.
The empty energy is zero after removing the common counter
constant. A shared phase drift cancels in
$P_c=C_{c+}\overline{C_{c-}}$. Measuring individual arm frequencies
below needs the fixed reference. The product is the characteristic
function of the difference of two independent spectral draws.

Use the all-positive source calibration in the clock experiment.
Write $\Theta_x$ for half the initial tilt slope.
Since $d_C=1$, the calibrated ticks for these releases are
$h_0=\Theta_0(d_C/d_0)/M_5$ and $h_C=\Theta_C/M_5$.
This assumes those instrument rates persist across changes of
preparation. The [reader](spectrum.py) takes the first 15 positive
odd ticks of $-\Im P_c$ and uses the same slope bound as for the
clocks. The absolute spectral weights now sum to one. The mean is

$$
 \mu_c=\langle H\rangle_{c+}-\langle H\rangle_{c-}
      =2M_4(1-3\lambda c M_1).
$$

All three colours have the same exchange here. Their means
factor across distinct components. Every flux term annihilates
the initial electric word, and all transport terms have zero
mean. The cross terms with the weak component account for the
factor in parentheses. Thus $(\mu_++\mu_-)/4=M_4$.

### A bound from finite returns

Take $N=32768$ readings at stride 12, starting at zero. The
absolute row sum of the cut generator is at most 80, so even
the differences fit on the unaliased branch $160\cdot12h_0<\pi$.
For either an arm or a product train $p_j$, evaluate

$$
 F(a)=\frac{\Re p_0+2\Re\sum_{j=1}^{N-1}(1-j/N)p_j e^{ija}}N
$$

on $8N$ equally spaced phases. Each frequency contributes
$(\sin(Nu/2)/(N\sin(u/2)))^2$ with $u$ its angular displacement
from $a$. This is at most one everywhere and at most
$\ell=(N\sin(4/N))^{-2}$ outside circular radius $8/N$.
Consequently the weight in the window is at least
$(F(a)-\epsilon-\ell)/(1-\ell)$. This holds simultaneously at
all phases. The complex error of each arm is at most
$r=\sqrt2\,10^{-6}$ from the two quadratures. Use
$\epsilon=r(2+r)+10^{-10}$ for either train. The normalized
weights have absolute sum one. Reject a window crossing the
phase cut or with lower bound at most half.

| Colour signs | Mean difference | Majority interval | Weight at least |
| --- | ---: | ---: | ---: |
| Negative | 26.2467 to 26.2533 | 26.6629 to 26.6959 | 0.681 |
| Positive | 21.7467 to 21.7533 | 22.0368 to 22.0697 | 0.710 |

The two intervals combined with the same factor of one quarter
miss the mean. This distinction survives switching off the pair
interaction. With global charges the chosen filter resolves
neither product majority. That result leaves other bands and
larger windows open.

## 2 · Can the occupants stay together and arrive?

The following predictions use the generator after the local
frequency reader has fixed its window. For each of the four
individual trains that window contains two eigenvalues on the
one-spin path. The launch itself remains unfiltered.

For a numerical eigenbasis $V$ put $d=\|V^\dagger V-I\|_F<1$.
Its polar isometry $W$ is within $b=d/(1+\sqrt{1-d})$ in operator
norm. With $E$ the diagonal table, bound
$\|HW-WE\|\le\delta$ by the Frobenius residual of $V$ plus
$2\|H\|_{\rm bound}b$ and rounding allowances. For a square basis
this bounds $\|H-WEW^\dagger\|$. Check both window boundaries
against the eigenvalue uncertainty $\delta$. For separation $g$
from the other entries, the projector error is at most
$2\delta/(g-\delta)$. Indeed each of the two selected columns
has norm at most $\delta/(g-\delta)$ outside the true window by
its residual. Their Frobenius bound suffices for the angle of
the two equal-rank spaces.

Let $p$ bound the launch projection length in the band from below
and $s$ bound the length retained at a common home for every unit
vector in the band. Obtain the second from the norm on words
split between homes. The band is invariant. Thus at every delay
the probability of a common home is at least

$$
  [p s-\sqrt{(1-p^2)(1-s^2)}]_+^2 .
$$

This is the triangle inequality for angles, with the normalized
projected vector as intermediate direction. Each delay uses a
fresh preparation. Continuous monitoring would change the law.

For reception in the same word at C the two selected real overlap
products $a,b'$ have opposite signs. Choose the integer receiver
tick nearest their half beat. For a phase miss at most $\theta$
the two terms give amplitude at least
$(|a|+|b'|)\cos(\theta/2)$. Subtract the sum of absolute products
outside the window, the polar replacement cost $(2+b)b$ and the
evolution error $t_{\max}\delta$ before squaring the positive
part. The last bound follows by integrating the residual in time.

| $c,w$ | Common home at any delay | Same word at C at its appointment |
| --- | ---: | ---: |
| $-,-$ | 0.70 | 0.61 |
| $-,+$ | 0.40 | 0.34 |
| $+,-$ | 0.46 | 0.40 |
| $+,+$ | 0.74 | 0.66 |

The [independent check](test_release.py) computes the returns again
in the normalized colour orbit basis and evolves directly at the
two ends of each timing interval. The table gives lower bounds.
It does not establish a path through an independently reconstructed
volume.

## 3 · Restoring both spin slots

The [spin calculation](spin.py) keeps all complex transport
elements on the same path. Each component has twelve orbitals.
The three colour components are distinct fermions. Their orbital
operator and charge agree, so a symmetric orbital input stays
in the symmetric subspace. This follows by permuting the three
fixed-number tensor factors. It makes no change to exchange signs
in the exterior code. The resulting dimension is
$\binom{14}{3}12=4368$. The [reduction](multiplet.py) uses normalized
orbit sums. An off-diagonal move from $j$ to $i$ has factor
$\sqrt{n_j(n_i+1)}$ by counting source and target words.

Prepare all four negative $X$ modes at 0. Allow any of the four
symmetric colour spin states times either weak spin, including
entanglement with a reference. Let $L$ embed this eight-dimensional
space at 0 and $R$ embed the same space at C. The receiver first
checks the four local occupations and parity sector. Every other
outcome counts as a failure.

The first one-spin appointment and the corresponding two-spin
appointment both lie between 131691.33 and 131691.35 transport
units. Throughout that interval the two-spin probability of
receiving the same spin-up word is below 0.027. Rounding local
appointments cannot account for the difference from 0.61.

### A receiver clock without a mass input

Use the [long calibration](calibration.py) on the same two open
contacts. Before each pilot release prepare all counters at zero.
This second invariant sector has no mixing. The pilot alone is
neutral, with zero flux, so the two parity amplitudes propagate
by opposite signs of the calibrated transport $T$. Launch positive
$X$ with spin up at C. Record $X$, $-Y$ and the home total at C.
Outside C both signed payoffs are zero. At delay $t$ let $u,v$
be the two spin vectors retained at C from $e^{\mp itT}$ applied
to the input spin. The three means are the real and imaginary
parts of $v^\dagger u$ and $(\|u\|^2+\|v\|^2)/2$.

The apparatus supplies a stable tick in $(0,0.025]$ and a local
start flag. It must keep that tick across the two counter
preparations. Use the powers of two from 1 to $2^{29}$, then
$3\cdot2^{28}$ and $7\cdot2^{27}$ ticks. At the final appointment
also read 512 and 256 ticks earlier on separate releases. These
two added settings were chosen after a weak return at a test tick
of 0.01123 left an interval of width $9.8\cdot10^{-11}$. The
revised width there is below $3.5\cdot10^{-11}$. This is a design
comparison. No uniform precision over tick settings is assumed.

Divide the initial tick interval into 256 cells. At each subsequent
gate halve every surviving cell. For width $w$ at shift $n$, keep
a cell if all predicted means at its centre agree within the
reading error plus $n w\|T\|$ and numerical allowances. The slope
of each mean in duration is bounded by $2\|T\|$. Use a spectral
residual as above and add $10^{-6}+2\cdot10^{-14}t$ at duration
$t$ for numerical evaluation.
Retain the hull of all surviving cells, including aliases. At a
work limit return the current hull without narrowing it further.

For radius 0.02 and joint risk 0.01, Hoeffding's inequality for
scores in $[-1,1]$ gives 49762 independent repetitions per axis
and shift for the 105 means. This is a sufficient count. The
report calculates an envelope for **all** data within this
radius of the predicted means. It uses twice the radius plus the
error in the prediction used as centre. A cell retained from any
such data survives in this enlarged search by the triangle
inequality on the same nested grid. The report also gives a
separate check from the short reciprocal clock at counter two.
Only the long envelope sets the two-spin timing errors.

### An explicit local recovery and its error

The later appointment was selected by scanning a compressed
model up to 20 million units in steps of 1000 for a large least
transfer amplitude. Use 1054400000 ticks at C for the chosen
pilot. At the nominal tick of 0.0125 this gives 13180000 units.
The pilot interval covers the possible timing error here.

Use 24 orthonormal trial columns $W$ after polar correction of
$V$ with diagonal energies $E$ and residual $\delta$ as before.
No eigenvalue count or gap enters this argument. Integrating
the residual for either time direction gives
$\|U(t)W-W e^{-itE}\|\le |t|\delta$.
Let $p,q$ bound the least singular values of $W^\dagger L$ and
$W^\dagger R$ from below. At the centre $t_0$ of the inferred
interval use

$$
 A=R^\dagger V e^{-it_0(E-e_*I)} V^\dagger L ,
 \qquad e_*=(\max E+\min E)/2 .
$$

Up to common phase, $R^\dagger U(t)L$ differs from $A$ by at most

$$
 \epsilon=\sqrt{(1-p^2)(1-q^2)}
   +2t_{\max}\delta+(\max E-\min E)\Delta t/2
   +(2+b)b+10^{-8},
$$

where $\Delta t$ is the half width. Indeed the part outside $W$
at both ends gives the first term. Evolution of the projected
launch costs one residual. Transfer from the complementary
launch into $W$ costs the other by the reverse bound. Centring
the energies bounds the phase variation. The remaining terms
cover the polar replacements and numerical evaluation.

At C apply the success operator $K=\sigma A^{-1}$ where
$\sigma$ is the least singular value of $A$. Its norm is one.
The complementary effect is $I-K^\dagger K$. The report gives
the matrix for this detector when $\sigma>\epsilon$. On success
the unnormalized output lies within $\epsilon$ of $\sigma$
times the input up to phase. Tensoring with an untouched reference
preserves the operator bound. The success probability is at least
$(\sigma-\epsilon)^2$. By the tangent to that error ball, fidelity
with the input conditional on success is at least
$1-(\epsilon/\sigma)^2$.

* Success exceeds 0.28 and conditional fidelity exceeds 0.96
  uniformly on the eight-dimensional input. Without spin recovery
  the spin-up to spin-up probability remains below 0.052.
* The common-home probability exceeds 0.58 at every delay up to
  this appointment. Apply the angle bound of section 2 with
  $p-t_{\max}\delta$ and the least common-home projection length
  of the trial space. This is an ensemble statement at each delay.
* The same bound on success falls to zero for the global and
  zero-interaction comparisons. This leaves their optimal
  recovery unresolved. Losing timing precision can likewise
  remove the guarantee.

The numerical checks use floating point residuals and explicit
allowances. They are reproducible estimates under those allowances,
without directed rounding. The [tests](test_release.py) change
the trial seed, compare against direct short evolution and verify
the local filter. The readout requires a calibrated transport,
long coherence, a controller and the specified receiver. The
source is neutral and contains four fermions. Recovery tests a
composite signal on two contacts. Establishing a free charged
species, its spin under spatial rotations, its dispersion and
the observers' independent proper-time standard remains open.

## 4 · Can the observers challenge the spin transfer themselves?

Observer 0 draws a uniform random basis and one of eight uniform
labels independently on each trial. The two bases are the eight
columns above and their threefold Hadamard transform. At C the
same filter must act before the choice of basis is revealed. A
trusted analyser then measures in that basis. Compare the label
only after recording a result. The launch, transport and filter
have no other channel to send the label or basis. Count all
failures, including an absent return.

The [count reader](witness.py) scores a match as 1, a wrong
accepted label as $-15$ and a failure as zero. A positive mean
excludes even mixtures of transfers with at most seven coherent
dimensions under these instrument assumptions.

To see this, apply the success map to one half of a normalized
maximally entangled vector $\Phi$ in dimension eight. Its
unnormalized output $J$ has trace equal to the mean success
probability $p$. This is a calculation with the map. Only local
preparations enter the test. For a basis $B$, the agreement
projector $P_B$ sums the orthogonal projectors on
$\bar b\otimes b$ for columns $b$ of $B$. The joint probability
of success and agreement in that basis is $\operatorname{tr}(JP_B)$.
The two such projectors multiply in either order to
$|\Phi\rangle\langle\Phi|$ since all squared overlaps equal $1/8$.
Their sum is bounded above by identity plus that projector.

For any vector of Schmidt rank at most seven, squared overlap
with $\Phi$ is at most $7/8$ times its squared norm by
Cauchy-Schwarz on the singular values. Thus if $J$ is a mixture
of such vectors, the average joint agreement probability $a$
obeys $2a\le(1+7/8)p$. The expected score $p-16(p-a)$ is then
nonpositive. A filter that projects away one label saturates
this inequality. Dephasing in the first basis can preserve every
first-basis label and still fails this test.

In the predicted transfer $a>0.96p$ and $p>0.28$, so the
mean score exceeds 0.1008. For 300000 independent trials subtract
$16\sqrt{\log(100)/(2\cdot300000)}$ from the empirical mean for
a one-sided 99 percent lower bound. Twice this margin is below
0.1008. Conditional on the timing envelope and ideal apparatus,
the lower bound is therefore positive with probability at least
0.99 by the opposite tail. The timing budget has its own 0.01
risk. These are sample requirements and predictions. The
observers have yet to collect such a record.
