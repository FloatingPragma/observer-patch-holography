# Can a single clock convert both internal excitation prices?

**OW-14 and OW-15 · 2a.** At one holder, the short-arc excitation phase
is negative on N and positive on P in the convention below.
Even allowing full turns, a common positive conversion of the measured
prices misses at least one beat by **more than .35 radians per sweep**
in the range below. Each comparison stays within one charge sector.
Independent constant prices on N and P, including the price of the
parked companion, cancel separately.

[Replay](line_clocks.py) · [Readings](line_clocks.json) · [Tests](test_line_clocks.py)

## A single charge question

**2b.** Use the [ten World homes](../baryons/GUIDE.md) at Level 202,
v5 job `20261216-v5-r13952-02`, shot 0. The receipt repeats the manifest
digest. Use the [occupied follow-up](README.md), including coherent
electric writes, with shortcut and faces held, zero exterior and contact
8 parked. The tenth label stays 4 on N, 5 on P. Count A (6,2),
B (7,1,5), C (4,0), D (3) including waits as one sweep on these
holders' clocks. The [embedding](../row_13/embedding.py) identifies
the signed colour sector on this registration.

Supply two repeating lines per arm with the first and second
[selector prices](selector.json). The code uses phase shifts to
prepare them by inverse iteration and checks return residuals below
$10^{-11}$. The phase decoder uses only the following frequencies.
The argument uses these particular inputs. Their minimality and the
selector’s acceptance of any other input are immaterial.

At **1557806464**, ask only whether the local charge is positive.
On fresh copies prepare $(v_0+zv_1)/\sqrt2$ with $z=1,-1,i,-i$.
Keep all trials, without any record distinguishing the two lines.
For each delay $n$, form $Z_n=(p_1-p_{-1}+i(p_{-i}-p_i))/2$ from
the four frequencies. The receipt sets the phase origin for each arm
by maximizing at launch. An unknown constant origin cancels.
If the sweep multipliers are $e^{-iq_j}$, then
$Z_n/Z_0=e^{-in\omega}$ with $\omega=q_1-q_0$ modulo a turn.

| Arm | Excitation price $d$ | $\omega$ from counts 0 and 4 | Launch contrast | Held $p_1$ at count 20 |
|---|---:|---:|---:|---:|
| N | .357200 | −.227230 | .142476 | .672482 |
| P | 1.023589 | +.902537 | .131933 | .627068 |

Predict $Z_5=Z_0(Z_1/Z_0)^5$ and retain the same mean of opposite
ports. Direct propagation agrees to $10^{-7}$. Substituting the price
for the beat misses $Z_5$ by more than .28 and .078 respectively.
A distinguishing launch record erases the modulation altogether.
The site and delay were chosen in analysis. No cross-arm phase
standard, opening of 8 or coherent timing arms enter this check.

## Why a common conversion fails

Read $d$ by subtracting the two [four-count prices](SWEEP.md),
including every electric cut. The [pair calibration](../action/three_rates.md)
concerns the registered two-coefficient family with common exposure.
Take its sign convention and transfer to the held gauge and calendar as
hypotheses. Suppose the conserved prices encode the sweep generator up
to a common factor $c$ and any arm-specific constant. Then
$c d=\omega+2\pi k$ on each arm, with unrelated integers.

Allow .0011 per line price and .0001 per raw port including preparation
and calibration. These are required errors. The angular allowance is
below .0022 per beat since each complex error is at most $\sqrt2\,10^{-4}$
at modulus above .13. For $0\le c\le18.6$ the test intersects intervals
$$
 |c d-\omega-2\pi k|\le .35+.0022+18.6(.0022).
$$
No intersection survives, even with $|k|\le4$ on each arm.
Larger windings exceed the right side. Allowing either sign of $c$
still excludes a fit within .13. The range covers every conversion
whose predicted gaps are bounded by the sum of the registered layer
spectral widths, at most $4(172/108)+8\pi/2$ from the cuts and odd
terms. That ceiling on a proposed logarithm is an additional hypothesis.
Arbitrarily large lifts have [separate ambiguities](../action/lifts.md).

## The beat forces variation within a sweep

There is also a lower bound on a fresh comparison. Write
$H_t=V+(\pi/2)K_t$ at each layer, with $V=\sum E_j^2/108$ and $K_t$
the sum of active odd projectors. Sum their **generator variances**
$W=\sum_{t,j}\operatorname{Var}_{v_j(t)} H_t$ over the four layers
and both inputs of one arm. Put $\gamma=|\arg e^{i(d-\omega)}|$.
Then
$$
4W\ge\gamma(2\pi-\gamma).
$$
For the proof interpolate each registered exponential over a unit
parameter. Take the excited path tensored with the conjugate lower
path and remove the instantaneous mean generator by a phase.
The resulting unit vector has zero inner product with its derivative,
integrated squared speed $W$, and returns with phase $d-\omega$.
Conjugate if needed so the phase is $\gamma$. Its Fourier expansion
on length four has frequencies $(\gamma+2\pi k)/4$. By orthogonality
and Parseval the squared coefficient norms are weights of sum one,
with mean zero and second moment $4W$ for $x=\gamma+2\pi k$.
Average $(x-\gamma)(x-\gamma+2\pi)\ge0$ to obtain the bound.
The parameter enters only the proof. No fractional clock reading is required.

With the errors above this requires $W>.82$ on N and $W>.17$ on P.
The independent second moments give **7.21080** and **6.49474**.
Use joint cuts for $V^2$ and joint disjoint odd tests for $K_t^2$.
For $O_e=(1-S_e)/2$, the mixed term uses
$\{V,O_e\}=V-\bar V_e S_e$ with $\bar V_e=(V+S_e V S_e)/2$.
Measure this swap-invariant bin and the dressed sign jointly on
separate copies, preserving coherence between the two orders.
The compatible sign and bin detectors are supplied. The test checks
the reconstruction against direct generator norms. A constant
logarithm diagonal on these lines duplicates the sweep-end charge
beats with zero within-line variance. Its own moments cannot also reproduce
these registered action readings. An effective sweep description can
retain the measured prices as distinct observables. This distinguishes internal excitation
prices from a common clock generator in the stated class. It leaves
the rest reference, the preparation of a free body and both absolute
masses open.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v5.openwave.row_14
.venv/bin/python -B -W error -m "$p.line_clocks"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_line_clocks"
~~~
