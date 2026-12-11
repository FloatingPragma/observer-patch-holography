# Can observer 10 turn the charge as a spinor?

The lower single at 10 can give a perfect minus sign and return its charge when the order of two internal turns is reversed. Each turn on its own must then change the charge with certainty. If both turns keep the charge, the sign disappears. This distinction holds for every unitary on the weak pair, including words longer than the detector menu. [Calculated readings](identity.json) · [Replay](identity.py)

## What is compared

The [Level 1 journal](../../../runs/level1-seed2026120113.npz) of `20261203-electric-seams-v1` records a strict birth at 10 and 11. Both report slot 1 and zero electric change there. Observer 10 reports a single with charge −3 thirds, 11 a single with charge zero. The [manifest receipt](../../row_30/cap_reading/readings.json) gives SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. The replay checks the journal digest and both ends of this event. The lower-at-10 branch of the [strict write](../../../electric.py) has weight ½. The comparison starts on this recorded herald.

Use fresh replicas of the [balanced preparation](../closed_field_work/README.md) with the three supplied colour thirds at 75, 76 and 77. Park the stock at 11, the vacancy at 13, the references and the electric links. The divergences are fixed by the preparation. Individual seam values in the radiative vacuum need no sharp assignment. The booked exchange from 10 to 13 distinguishes the lower and upper singles by changes of +3 and 0 thirds. The comparison below keeps that calibration and applies only the weak operations at 10. A conversion to the upper with the links parked disagrees with the initial Gauss calibration. It is a failed charge comparison, even if a second operation restores the initial reading.

On separate replicas observer 10 reads the terminal charge after operation $A$ alone or $B$ alone. Write $x,y$ for the respective probabilities of losing the −e reading. A supplied coherent path bit compares $AB$ with $BA$ in the same frame. Both paths use the same two operations, phases included, with no intermediate record. Recombine at equal amplitude, with identical arms defining the plus port. Record the port and terminal charge together. Each of the four counts has the full number of heralded trials as denominator. The numbers here are predictions for that reader. The journal contains the birth, with no coherent order trial.

## The single-line bound

Let $u$ be the lower level, $P=|u\rangle\langle u|$ and $Q=I-P$. The following argument allows any dimension for the other levels. It requires a single accepted line and two fixed unitaries, including every participating degree of freedom. Identical passive references factor out. Put $a=\langle u|A|u\rangle$, $b=\langle u|B|u\rangle$. Both $\|QAu\|$ and $\|QA^\dagger u\|$ equal $\sqrt{x}=\sqrt{1-|a|^2}$, and likewise for $B$. Thus

$$
 \langle u|AB|u\rangle=ab+\langle QA^\dagger u,QBu\rangle,\qquad
 \langle u|BA|u\rangle=ab+\langle QB^\dagger u,QAu\rangle .
$$

Each correction has magnitude at most $\sqrt{xy}$. The half difference cancels $ab$, giving the sharp bound

$$
  \Pr(-,\mathrm{return})=\tfrac14|\langle u|(AB-BA)|u\rangle|^2\le xy.
$$

For perpendicular spin-half turns through π, the two operators anticommute. With charge retained throughout, the minus and charged reading would occur with probability one at $x=y=0$. The single charged weak level excludes this response. An observed violation, with uncertainties in path balance, single-turn loss and joint counts included, would reject the single-line description or its instrument assumptions. A path-dependent phase, an unread record of the order or a change of apparatus between the calibrations and the two arms invalidates the comparison.

The half sum also gives a bound without resolving the final line. With $s=x+y$ and $(r)_+=\max(0,r)$,

$$
 \sqrt{\Pr(+)}
 \ \ge\ \left(\sqrt{(1-x)(1-y)}-\sqrt{xy}\right)_+
 \ \ge\ (1-s)_+ .
$$

For $s<1$, rationalize the difference. Its denominator $\sqrt{(1-x)(1-y)}+\sqrt{xy}$ is at most one by Cauchy–Schwarz. If the input is a unique ground line with a gap at least $g>0$, the two mean excess energies after the individual operations obey

$$
 \Delta_A+\Delta_B\ \ge\ g(x+y)\ \ge\ g\left(1-\sqrt{1-\Pr(-)}\right).
$$

Here $x,y$ count loss of the ground line, including excitations with unchanged charge. The implication uses the spectral lower bound $H-E_0\ge gQ$ on the full accessible sector. It applies to a dressed ground line when the same operator, sector, gap and preparation apply to both actions. A detector application needs a calibrated total energy comparison, including the field and the controller's work. A truncated spectrum alone supplies no such calibration. For a finite comparison use a joint lower bound on the gap and minus probability and a joint upper bound on the sum of excess energies. A split pair in an applied bias does not establish the free spin content.

## The ground line with every field occupation included

Allow the charge to move on the connected component of 10 in the [release apparatus](field.py), keeping 11, 75, 76 and 77 fixed. The following conclusion is for the [simultaneous hopping Hamiltonian](release.py). It holds for every finite connected graph with positive rates on its edges, finite real site potentials, finitely many strictly positive oscillator frequencies and real displacement vectors. Each site has one charged label and the full oscillator space. Write $H=H_0-K$, with

$$
 (H_0)_i=\sum_j\omega_j a_j^\dagger a_j+V_i+\tfrac12\sum_{k\sim i}\gamma_{ik},
 \qquad K_{ki}=\tfrac{\gamma_{ik}}{2}D(z_{ik}),\qquad
 D(z)=\exp\!\left[\sum_j z_j(a_j^\dagger-a_j)\right].
$$

The rate is symmetric and $z_{ki}=-z_{ik}$. In dimensionless oscillator positions, $D(z)f(q)=f(q-\sqrt2 z)$. Even when the displacements around a cycle do not sum to zero, each hop sends nonnegative functions to nonnegative functions. The finite oscillator family has only finitely many occupation lists below any fixed energy. Thus $H_0$ has compact resolvent, and the bounded self-adjoint perturbation $-K$ preserves compact resolvent and a lower bound.

For $t>0$, the oscillator heat kernel is strictly positive by [Mehler's formula, Lemma 3.6.6](https://web.math.ucsb.edu/~dai/book.pdf#page=69), applied separately to each mode. Here $t$ is a proof parameter. Expand $e^{-tH}$ in ordered insertions of $K$ between factors of $e^{-sH_0}$. The terms of order $n$ have norms bounded by $e^{-t\inf H_0}(t\|K\|)^n/n!$. Every integrand preserves nonnegativity. For any nonzero nonnegative input, choose a site supporting it and a path to any chosen output site. The term following that path with all intervening intervals positive yields a strictly positive function there almost everywhere. Consequently $T=e^{-tH}$ improves positivity.

A real ground vector maximizes $\langle f,Tf\rangle$ at fixed norm. If its positive and negative parts are both nonzero, replacing $f$ by $|f|$ increases that quantity by $4\langle f_+,Tf_-\rangle>0$. Thus every real ground vector has one sign, and application of $T$ makes that sign strict. Two such vectors cannot be orthogonal. Since the operator is real, the ground eigenspace is one-dimensional over the complex numbers as well.

The initial charge at 10 with the [c5 radiative vacuum](../../../SPEC.md) has a positive Gaussian at site 10. Its overlap with the ground vector is strictly positive. This proves nonzero ground weight without an occupation cutoff. It gives no numerical lower bound by itself. Neither ground preparation nor relaxation follows. The argument does not apply to a discrete product of field and hopping steps, an additional spin factor, or arbitrary phase factors in the hops. A control on a three-cycle with zero displacements, unit rates and zero bias illustrates the sign dependence. Reversing every hopping sign preserves the routes and changes the vacuum eigenvalues from $0,3/2,3/2$ to $1/2,1/2,2$.

## Changing the apparatus around a loop

Could a geometric sign appear if the apparatus changes between turns? Take any finite cycle of these ground lines in the same position and oscillator representation. Consecutive normalized positive ground vectors have strictly positive overlap. Their cyclic product $c$ is therefore positive. All choices of the individual vector phases cancel. Closing the loop by a permutation of labels or an ordinary change of real position coordinates that preserves positivity gives the same sign.

An ideal coherent reader can compare the ordered ground projections with an idle reference. Prepare the first line, project successively onto the others and finally back onto the first. Keep a common success flag and preserve phase on that branch. With an equal path split, success at the two ports has probabilities $(1\pm c)^2/4$ and rejection has probability $(1-c^2)/2$. The difference of the two success probabilities is $c$. Attenuation alone can thus give a minus count. This test is specific to the geometric sign. Dynamic phases, complex hops and a controller that writes a path phase require their own calibration.

The [two-site control](identity.json) takes eight angles $\theta_j=(j+1/2)\pi/4$ for $j=0,\ldots,7$, a vacuum with zero displacement, and rate $2t$ with $t=|\sin\theta_j|$. The site potentials are $1\mp\cos\theta_j$. The two vacuum energies are $t,t+2$. Keep the same basis and reader throughout. With off-diagonal entries $-t$ the positive ground vector has angle $\arccos(\cos\theta_j)/2$. Six overlaps equal $\cos(\pi/8)$ and two equal one, so $c=0.6218592$. Replacing those entries by $-\sin\theta_j$ leaves both energies unchanged. The ground vector has angle $\theta_j/2$ and the closing overlap changes sign, giving $c=-\cos^8(\pi/8)=-0.5307900$. These projections test sensitivity on a supplied apparatus. The recorded birth at 10 supplies no such loop.

## A detector bound for a partial ground preparation

Suppose each turn preserves the ground line of this same Hamiltonian. This holds, for example, for unitaries commuting with $H$. The minus amplitude $D_-=(AB-BA)/2$ vanishes there and has norm at most one. Hence $D_-^\dagger D_-\le I-P$. With a lower bound $w$ on the ground weight of the actual input, $\Pr(+)\ge w$ even for a coherent superposition with excited levels. The perfect minus prediction fails on the unfiltered 10 and vacuum input too.

Let $r$ be a lower bound on detecting a plus when it occurs. On $N$ independent fresh heralds the probability of zero detected pluses is at most $(1-rw)^N$. Count missed detections among the heralds. At unit efficiency the [base setting](weigh.json) gives two estimates. With a ground weight of at least $0.0007098$ on the unfiltered launch, 6,486 heralds bring this probability below 1%. After four [line filters](clock.py) of 16,384 durations each, one accepted herald suffices. Its conditional excited weight is below $1.47\times10^{-8}$. The acceptance probability is at least $0.0006656$, so 6,917 independent lower-at-10 launches bound the risk of no filter acceptance below 1%. These risks are separate. A plus reading alone cannot identify the ground line.

For imperfect actions let $g$ be a positive lower bound on the gap and $E_A,E_B$ upper bounds on mean excess energy above the ground after each individual action. Include uncertainty in the reference energy. Use the same input or the same lower weight bound on all three preparations. Define

$$
 R_w(p)=\begin{cases}
  (\sqrt{pw}+\sqrt{(1-p)(1-w)})^2 & 0\le p<w,\\
  1 & p\ge w.
 \end{cases}
$$

An event with probability at most $p$ on one of the actual and ideal inputs has probability at most $R_w(p)$ on the other. Indeed, purify the actual input and project that purification onto the ground line, normalizing the projection. Their overlap is at least $\sqrt w$. For any binary effect, Cauchy–Schwarz on the effect and its complement bounds that overlap above by $\sqrt{p_1p_2}+\sqrt{(1-p_1)(1-p_2)}$. Thus the angles $\arcsin\sqrt{p_i}$ differ by at most $\arccos\sqrt w$.

Apply this transfer to the excitation fractions after $A,B$, then to the minus detector. With $s=\min(1,R_w(E_A/g)+R_w(E_B/g))$, the actual minus probability is at most $R_w(s(2-s))$. Both operations and the path reference must be the same across the comparisons. A measured lower bound above this ceiling rejects the combined premises. Statistical calibration failures add to the test risk by a union bound. Systematic path and detector errors need separate bounds. The single-line test on the weak code does not require the energy calibration.

For example, use the base gap lower bound $g=0.00981$ and the filtered weight bound above. If the measured excess after each turn is at most $10^{-5}$ in the same energy units, the minus probability is below $0.00412$. This is an instrument requirement for that sensitivity. No single-turn energy acquisition enters the receipt.

## What the calibrated operations do

For port $p$ let $w$ be its unit weak axis. The [registered pulse](../../../coupled/make_tables.py) is $I+(e^{-it}-1)(I+w\cdot\sigma)/2$ on the weak pair. A single pulse loses charge with probability $(1-w_z^2)\sin^2(t/2)$. The opposite-port turn, with angles $t,-t$, loses charge with probability $(1-w_z^2)\sin^2 t$. No port has $|w_z|=1$. Hence the latter preserves charge just at $t=n\pi$, giving $(-1)^n I$ on the weak pair. Odd $n$ turns the polar frame through π about a fivefold axis. The full frame returns at $2n\pi$ with weak sign +1. The [twofold axis that preserves charge](../../row_07/turn_sign/README.md) is a different chart. Its two lifts act diagonally and commute on the lower line.

The [table](../../../coupled/table-contract.json) contains 60 shortest chart words and their inverses. Count slots, including duplicate actions. For each of 157 trials $T$ the raw and corrected operations are $TC$ and $C^\dagger TC$.

| Arm | Charge preserved | Smallest positive loss, approximately |
| --- | ---: | ---: |
| Raw | 52 of 18,840 | 0.000321276859 |
| Corrected | 1,560 of 18,840 | 0.003589838486 |

The idle trial and twelve ordered opposite pairs are scalar on the weak pair, since opposite projectors sum to identity. These thirteen trials work on every corrected slot. On the raw arm they work on slots 0, 1, 112 and 113, whose chart actions are $I,I,iZ,-iZ$. These are endpoint tests. They permit intermediate losses.

To exclude every other zero, the replay evaluates the neutral amplitude in the cyclotomic ring generated by $z=\exp(2\pi i/60)$, with the denominators of the projectors inverted. It substitutes 600 modulo 661. This residue has order 60, so the cyclotomic relation holds. The images of $i,\sqrt5,\|w_{\rm unnormalized}\|$ come from $z^{15},1+2(z^{12}+z^{-12}),z^9+z^{-9}$. All denominators are invertible. A nonzero residue proves a nonzero amplitude. For the zeros the direct identities above supply the proof. The separate [floating-point reconstruction](../../../coupled/electric_audit.py) checks every loss against $(1+C_{ZZ})/2$ from the authenticated table. The equality follows from $C_{ZZ}=-\mathrm{tr}(ZUZU^\dagger)/2$ for a weak operation $U$. This checks the calibration, without assuming the archived sharp branch was a coherent singlet.

## Controls and interpretation

| Operations | $x,y$ | Minus and charged | Minus and neutral |
| --- | ---: | ---: | ---: |
| Charge-preserving half-turn and inverse | 0, 0 | 0 | 0 |
| Chart words (2,6,6) and (2,2,6,6,6,6,2) | 1, 1 | 1 | 0 |
| First flip and charge-preserving half-turn | 1, 0 | 0 | 1 |
| Positive pulses at ports 1 and 4 | 0.066987 each | 0.003590 | 0 |
| Sixfold trial strength at the same ports | 1, 1 | 0.8 | 0 |
| Planted second charged level | 0, 0 | 1 | 0 |

The two flips are $-iX,iY$. Applying both axes also to observer 11 would swap the individual charges on each turn and multiply the two order signs to +1. For the two equatorial ports the squared cross product of their axes is $4/5$. At pulse angle $t$, the joint minus and charged probability is $(4/5)\sin^4(t/2)$. Multiplying all trial strengths by six keeps the same port symmetry and routes. The two-pulse charge always returns at $t=\pi$, even though each pulse loses it. The altered response changes the calculated probabilities and shares the single-line obstruction. The planted control lets the same two flips act within a two-dimensional charged subspace and leaves the neutral level alone.

A charge-preserving spinor response requires a further degree of freedom at the same charge. This test permits a collective excitation or an active electric dressing with that multiplicity. Identifying one requires an independently calibrated spatial action on the same excitation and its references. The internal signs give neither that identification nor a choice among lepton families.

From the repository root, verify the saved result and the controls with

```sh
python -B -m model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge.identity
python -B -m pytest -q model/candidate_laws/reciprocal_seam/openwave/row_02/dressed_charge/test_identity.py
```
