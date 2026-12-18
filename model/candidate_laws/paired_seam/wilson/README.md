# Reading a parity coupling with a separate clock

Observer 0 launches a pulse. Every receiving home records two bits.
The first measures local conversion. The second reports a change
of parity. Pool the frequencies and the observers can bound a
uniform coupling between the parity sectors without knowing the
spectrum of the sphere. They can also test whether the second bit
could itself serve as a clock with one frequency.

This is a declared extension of [Paired Seam](../README.md) using
the [v6 Wilson transport](../../reciprocal_seam_v6/geometry.py).
It uses a supplied parity intervention to test the instrument.
The baseline conserves parity. The calculation does not generate
that intervention from a density penalty.

Run the finite calculations and controls from the repository root.

~~~sh
python -m model.candidate_laws.paired_seam.wilson
python -B -m pytest -q -W error model/candidate_laws/paired_seam/wilson
~~~

The [source](source.py) uses the complete spheres at levels 1, 2 and
3 from the [checked archives](../../reciprocal_seam_v5/preparations.json),
release `20261203-electric-seams-v1`, seed 2026120113. The output
gives each SHA-256, launch address, settings, frequencies and intervals.
All records here are calculated probabilities on fresh preparations.

## 1 · What the two bits require

Use one charge block with global phase symmetry and no dynamical link
fields. The first-quantized carrier is a clock doublet times a parity
doublet times the two spin components at each home. This is a separate
construction with an extra bit. Write $D$ for the full area-symmetrized
v6 Wilson operator with its spin connection, unit Wilson coefficient,
all contacts and zero bare mass. With $X,Z$ Pauli matrices, take

$$
 H = (K Z+\rho X)\otimes I
     + I\otimes\left(Z\otimes D+M X\otimes I\right).
$$

The first bit uses the Paired Seam conversion hand, with $K=4$ or
$6$ from the port squares and $\rho=1$. The second uses the
[parity-paired v6 operator](../../reciprocal_seam_v6/SPEC.md#spinor-transport).
The two uses of $X$ act on distinct factors. The clock commutes with
every transport step in this continuous generator. The parity flip
anticommutes with the signed kinetic term. Combining the bits into one
would lose the first commutation relation.

Equivalently, on the clock factor use the fundamental annihilator and
dual creator as the two components. For the Hermitian parity operator
$B=Z\otimes D+M X\otimes I$, opposite dual transport
$a^\dagger B a-b^\dagger B^{\mathsf T}b$ becomes two equal copies of
$B$ up to a scalar by fermion anticommutation. The conversion pulse
mixes the copies. This identifies the one-excitation operator on a
reference with the dual orbitals filled. The comparison uses the
global charge branch. A local Gauss constraint would require a compatible
compensating preparation. The calculation supplies neither that
preparation nor the full many-body dynamics of v6.

## 2a · The clock and the parity test

Launch at home 0, spin up, both bits zero. On fresh copies repeat an
identical gate $j=1,\ldots,12$ times. Record the two bits, receiver
and spin on every shot. Sum over all receiver and spin alternatives.
Let $a_j,b_j$ be the two flip probabilities. The reference assumes that
the third clock reading lies on its first rising arc. If $s$ is the
unknown step length and $\epsilon=\sqrt{K^2+\rho^2}$ then

$$
 a_j=\frac{\rho^2}{\epsilon^2}\sin^2(j\epsilon s),\qquad
 b_j=\sum_l w_l \frac{M^2}{E_l^2}\sin^2(j E_l s),\qquad
 E_l^2=\lambda_l^2+M^2.
$$

Here $\lambda_l$ are eigenvalues of $D$ and $w_l$ are the spectral
weights of the launch, summing to one. The second formula follows by
squaring $B$ and exponentiating on each eigenspace. At zero coupling
the flip probability is zero. The [tests](test_wilson.py) compare the
sparse evolution with a second calculation from the spectral formula,
including each receiving home and spin separately.

The [reader](reader.py) uses $a_6/(4a_3)=\cos^2(3\epsilon s)$ to
recover $3\epsilon s$, then $a_3$ to recover $\rho/\epsilon$. Thus
it knows $\rho s$ without receiving $s$. For any positive mixture
$p_j=\sum_l c_l\sin^2(jx_l)$ with $p_1>0$,

$$
 p_1p_3-(p_2-p_1)^2=16 p_1^2\operatorname{Var}(\cos^2 x_l),
 \qquad \Pr(l)= c_l\sin^2(x_l)/p_1.
$$

Indeed $p_2/p_1$ averages $4\cos^2 x_l$ and $p_3/p_1$ averages
$(4\cos^2 x_l-1)^2$. A positive lower bound excludes a single
frequency for these readings. Zero can also mean aliased frequencies.
The parity records for the three nonzero study settings below exclude
one frequency at the given precision. The conversion records pass
this necessary test. Swapping the two inputs fails it.

## Reading the coupling without diagonalizing the sphere

Assume $0\le E_l s<\pi/2$. For the tested range $|M|\le4$ the
source checks this with the largest absolute row sum of $D$. This
is a bandwidth condition on the apparatus. Put $x_l=\sin^2(E_l s)$
and $c_l=w_l M^2/E_l^2$. Expanding the sine powers gives moments
directly from the parity counts,

$$
 m_n=\sum_l c_l x_l^n =
 4^{1-n}\sum_{j=1}^n (-1)^{j+1}\binom{2n}{n-j} b_j.
$$

On this arc $\arcsin^2\sqrt{x_l}=(E_l s)^2$. The series for
$\arcsin^2\sqrt x$ has positive coefficients
$d_n=4^n/(2n^2\binom{2n}{n})$. They follow by substituting the
series in $2x(1-x)f''+(1-2x)f'=1$ with $f(0)=0$ and $f'(0)=1$.
Their sum at one is $\pi^2/4$. Consequently

$$
 \sum_{n=1}^N d_n m_n \le M^2s^2 \le
 \sum_{n=1}^N d_n m_n+
 m_N\left(\pi^2/4-\sum_{n=1}^N d_n\right).
$$

The tail bound uses $0\le m_{n+1}\le m_n$. Take square roots and
divide by the measured $\rho s$. Each moment error is bounded by the
sum of the absolute binomial coefficients with their prefactor times
the input error. The calculation propagates the clock error separately.
Changing the sign of $M$ leaves all these probabilities fixed. Without
the frequency bound even one spatial line at zero kinetic energy hides
a shift of $\pi/s$ in $M$.

### What the v6 study settings give

The [v6 mass study](../../reciprocal_seam_v6/research/mass/run.py)
chooses a coupling 0.5 percent above the critical value on each sphere
for this row of its scan. Use the resulting
[rounded values](../../reciprocal_seam_v6/research/mass/receipt.json)
as interventions. The reader receives only the two sequences of
frequencies. At simultaneous absolute error $10^{-8}$ in each mean,
the outward rounded results are

| Level | Control step | Inserted $M$ | Read $\lvert M\rvert/\rho$ | Upper bound at $M=0$ |
| ---: | ---: | ---: | ---: | ---: |
| 1 | 0.080 | 0.229660 | 0.229650 to 0.229690 | 0.00197 |
| 2 | 0.036 | 0.330704 | 0.330670 to 0.330824 | 0.00437 |
| 3 | 0.014 | 0.480244 | 0.479995 to 0.480674 | 0.01123 |

The output also includes the settings 2 and 4 used in the separate
holography and wavepacket studies. This measures sensitivity to an
intervention under a specified generator. The error budget tests
precision on calculated means. Estimating the means from sampled shots
at this resolution could require very large preparations.

## Which exchange terms follow from a load penalty?

The [local calculation](exchange.py) tests the two-channel interpretation
of the [load term](../../reciprocal_seam_v6/SPEC.md#load-evening)
on one explicit four-component realization. Use one flavour and the
four independent CAR modes ordered by parity and spin. Let
$J_{\alpha\beta}=c^\dagger(\tau_\alpha\otimes\sigma_\beta)c$ where
index zero denotes the identity, and $N=J_{00}$. With the two chiral
mass directions $J_{10},J_{20}$ the complete identity is

$$
 5(N-2)^2=20I-\sum_{(\alpha,\beta)\ne(0,0)} J_{\alpha\beta}^2 .
$$

Indeed the sixteen Pauli products satisfy
$\sum_A A_{ij}A_{kl}=4\delta_{il}\delta_{jk}$. Contracting the
fermion operators gives $4N(5-N)$ for the sum including $N^2$.
The calculation checks every matrix entry on all sixteen occupations.

Keeping only $-(J_{10}^2+J_{20}^2)/2$ changes the outcome even at
half filling. On the six states with two occupations the density
penalty is zero, whereas the two-channel spectrum is
$-4,-2,-2,0,0,0$. No constant or function of total number repairs
this splitting. To test it, occupy $+\uparrow$ and an equal coherent
superposition of $+\downarrow$ and $-\uparrow$. On these two
determinants the reduced generator has eigenvalues $-2,0$. After
a local pulse with $\mu_0 s=\pi/2$ the return probabilities are
one under the density penalty and zero under the two channels.

This excludes an exact replacement by those two squares on this
carrier. A variational choice of exchange channels is a separate
approximation. The full density term commutes with each parity
population, as does the zero-coupling signed kinetic term. An isolated
single launch cannot acquire a parity flip from them. The calculation
leaves collective responses and many-body gaps open. An inferred
constant needs further checks against alternative operators and an
independent proper clock before it can support a species assignment.

## A tilted detector can report a coupling at zero

The first calculation assumes a known parity axis. Let the launch
and the receiver use the same tilted axis $u$ instead. For each
kinetic line put $v_l=(M,0,\lambda_l)$. The generator on that line
is $v_l\cdot\tau$. Squaring its matrix element between opposite
eigenstates of $u\cdot\tau$ gives the new coefficient in $b_j$,

$$
 c_l=w_l\left(1-\frac{(u\cdot v_l)^2}{E_l^2}\right).
$$

A zero energy contributes no flips. Even at $M=0$, a transverse
component of $u$ turns ordinary kinetic evolution into a flip.
The [six settings](axes.py) use equal proportions of both spin
launches at home 0. Use the same three perpendicular axes and
their three positive bisectors at both ends. The orientation of
the whole set can be unknown. Its relative angles must be known.

For each setting, the same moment bounds now measure

$$
 S_u=\mathrm{tr}\,G-u^\top G u,\qquad
 G=s^2\sum_l w_l v_lv_l^\top .
$$

Write $S_i$ for the three axial readings and $S_{ij}$ for the
bisectors. In their own frame the observers obtain

$$
 G_{ii}=(S_j+S_k-S_i)/2,\qquad G_{ij}=(S_i+S_j)/2-S_{ij}
$$

for distinct $i,j,k$. The largest absolute row sum of the entry
error bounds limits each eigenvalue error by the variational
principle. A missing zero eigenvalue refutes this two-direction
description. Matching records require a common conversion advance.

The average of the two launch spins gives
$\sum_l w_l\lambda_l=\mathrm{tr}(D_{00})/2=0$, since the on-site
Wilson term has opposite signs on the two spins. Thus in the
generator frame $G$ is diagonal. Its eigenvalue square roots,
divided by the observed $\rho s$, are the unordered values

$$
 0,\qquad |M|/\rho,\qquad \sqrt{\sum_l w_l\lambda_l^2}/\rho.
$$

Identify the kinetic value by repeating the preparation with the
control off and the transport unchanged. For the settings tested
here the kinetic value is the largest. An unresolved crossing,
unequal spin mixture or different orientations at the two ends
would require a new comparison.

On level 1 use $s=0.04$, sixteen readings per direction and a common
rotation vector $(0.4,-0.6,0.1)$ in radians. At absolute error
$10^{-8}$ the third axis alone reports 4.8133 to 4.8134 with
the control off. The six settings bound the middle value between
zero and 0.00978. With $M=0.22966$ they give 0.22945 to 0.22987.
The [controls](test_axes.py) also change the home, level and sign,
perturb the frequencies and reject six identical positive traces.
These measurements separate this particular alignment error from
a uniform parity intervention. They leave the sign undetermined.
