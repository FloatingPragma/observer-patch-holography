# A local bound for the curvature correction

**1, 2a and 2b · 18 December 2026.** The [third test](PLAN.md) resolves
a specified curvature term in the rate reports. At many of the same
writes a simple vector gives negative energy for its frozen quadratic
form. The fourth test, Reserve, prevents that failure. Its records
distinguish a change in overall speed much more clearly than local
variation or curvature. On a fixed optical interval from opening the
retained fraction itself goes to zero under refinement.

## Same observers, new preparations

For each arm four L1 and four L2 spheres settled with no launch. Receivers
0 and 79 or 0 and 319 checked matching active digests. The saved trials
include both receipts, all stops and the number of strict load repairs.
A write is one recorded active comparison round. Every home accumulates
its own phase until a transfer reads and resets its hand. The analysis
keeps the first and second halves connected. Later scores start after
\(\lfloor T/2\rfloor\) writes on each of the eight histories.

| Arm | Seed shift from original Dwell | Writes, all / later | Strict repairs | Corner rates, all / later | Hand signs, all / later |
|---|---:|---:|---:|---:|---:|
| [Action](ACTION.md) | +200 | 305 / 154 | 225 | 37,170 / 18,708 | 9,200 / 2,581 |
| [Instantaneous correction](curvature.json) | +300 | 422 / 212 | 227 | 60,684 / 30,384 | 12,757 / 3,979 |
| [Reserve](reserve.json) | +400 | 295 / 150 | 189 | 38,430 / 19,500 | 8,620 / 2,760 |

The [chart](../unison/round_screen/geometry.py) supplies positive corner
weights \(A_i\), edge stiffnesses \(w_{ij}\) and radius \(R\). Set
\(U_i=\sqrt{A_i},\ m^2=1.5/(4R^2)\), and use

\[
 (Gx)_{ij}=\sqrt{w_{ij}}(x_i/U_i-x_j/U_j),\qquad
 (Ld)_i=A_i^{-1}\sum_j w_{ij}(d_i-d_j),\qquad
 \gamma_i=A_i^{-1}\sum_jw_{ij}.
\]

With \(h=s=1/3\), the observed rate has error variance \(1/(2s)\).
The next proposal is \(b_i=1-\tfrac12{\bf1}_{|r_i|\ge\sqrt6}\).
Both arms start with all shares \(d_i=1\). The instantaneous arm
uses the proposal on the next write. Reserve filters it as below.
The hand advances by \(\pi/6\) times the face mean share. The coherent
half kicks use \(-hKx/2\) and the drift uses \(hDp\), where

\[
 D=\operatorname{diag}(d),\quad
 K=G^T\operatorname{diag}((d_i+d_j)/2)G+\operatorname{diag}(V),
 \qquad V_i=m^2d_i+(Ld)_i/4 .
\]

The coefficient \(1/4\) follows **if** one adopts the smooth metric
\(-d^2du^2+q\) of the [Action comparison](ACTION.md), with fixed round
spatial \(q\). In 2+1 dimensions \(d\,\mathcal R/8=m^2d-\Delta_qd/4\).
Here \(L\) represents \(-\Delta_q\). This is the chosen discretization.
A binary share history supplies neither smoothness nor an independent
measurement of spacetime curvature.

The [predictor](read.py) propagates the measured load impulses and
integrates the meter errors and recoils with their unchanged calibration.
At each step it uses only earlier rates for the shares. It scores the
next actual rate vector by its Gaussian log density. Conditioning on
an entire future pattern of bits would give a different law.
The physical sign comparison uses the separate X or Y outcome at each
actual hand read and reports mean squared error of the positive-outcome
probability. A lower Brier loss is better.

## Third test · a visible term with an indefinite form

On the instantaneous-correction trials the later rate score improves
by **344.441 nats** over omission, winning on seven histories. L1-3102
loses 1.270 nats. On Action the same addition costs **138.293 nats**,
losing on seven histories. L1-4002 gains 0.805 nats. The per-write
mean squared whitened innovation per corner is respectively 0.9916
versus 1.0119 on the corrected trials and 1.0141 versus 0.9975 on
Action. These are within-history comparisons of fixed predictions.

In the corrected trials the later hand losses are 0.127496 for the
local shares, 0.151192 for their antipodes and 0.241002 for full speed.
The corresponding Action losses are 0.126193, 0.151811 and 0.244640.
The curvature term changes neither the predicted hand phase nor
the direct displacement test at a given share history. These readings
alone cannot select its coefficient.

For every observed binary pattern [curvature.py](curvature.py) also
evaluates the corrected \(K\), including as a counterfactual on Action.
Since \(D\) is positive, \(D^{1/2}KD^{1/2}\) has the same inertia.
Independently choose \(x_i=U_i f_i\) with \(f_i=1\) on full corners
and \(6/5\) on half corners. On a mixed edge the gradient costs
\(3w/100\) and the extra potential contributes
\(w(d_i-d_j)(f_i^2-f_j^2)/4=-11w/200\). Hence

\[
 x^TKx=m^2\sum_i A_id_i f_i^2-\frac1{40}
                  \sum_{ij:\,d_i\ne d_j}w_{ij}.
\]

| Recorded shares | Writes | Negative minimum eigenvalue | Negative witness | Unresolved minimum |
|---|---:|---:|---:|---:|
| Action L1 | 102 | 0 | 0 | 0 |
| Action L2 | 203 | 199 | 199 | 0 |
| Corrected L1 | 64 | 0 | 0 | 0 |
| Corrected L2 | 358 | 340 | 335 | 0 |

The numerical cutoff is \(10^{-10}\) on either side of zero.
At L2-2103 write 2 the witness is −0.60158 and the minimum eigenvalue
is −0.002495. Five negative cases escape the particular witness.
These calculations test a frozen matrix inferred from records. An
instantaneous negative direction alone gives no growth rate for the
switched, driven and noisy process.

## Fourth test · retaining the share

With \(d\) the current shares, [reserve.py](reserve.py) computes a
simultaneous update from the current measured rates and old neighbours,

\[
 d_i^+=\min\!\left(d_i,
 \frac{m^2 b_i+A_i^{-1}\sum_jw_{ij}d_j}{m^2+\gamma_i}\right).
\]

All weights are positive. Thus \(1/2\le d_i^+\le d_i\le1\).
Inductively \((m^2+\gamma_i)d_i\ge m^2/2+A_i^{-1}\sum_j w_{ij}d_j\).
This holds initially. Both candidates in the minimum exceed or equal
the old right-hand side divided by \(m^2+\gamma_i\), and decreasing
the neighbours can only reduce that side. It follows that

\[
 Ld\ge m^2(1/2-d),\qquad
 V_i\ge m^2(3d_i/4+1/8)\ge m^2/2,\qquad K\succeq(m^2/2)I .
\]

The proof applies to **every** proposal sequence on this chart.
The reader reconstructs the shares from delivered rates by a separate
dense matrix recurrence. All 38,430 observed corner-writes meet the
pointwise bound to \(10^{-12}\). The lowest \(V_i/m^2\) is 0.71835.
The largest observed \(h^2\max_i(2\gamma_i+V_i)\) is 2.14808.

### What the bound controls

Put \(\gamma=\max_i\gamma_i\), \(B=17\gamma/8+m^2\).
The inequality \((a-b)^2\le2(a^2+b^2)\) bounds the gradient form by
\(2\gamma I\), and \(Ld\le\gamma/2\) pointwise. Hence
\(\|D^{1/2}KD^{1/2}\|\le\|K\|\le B\). The all-pattern bounds
\(h^2 B\) are 1.912 on L1 and 2.282 or less on L2. In particular
\(\rho=h^2B/4<1\) on both. For any chart satisfying this last inequality,
one frozen **unforced coherent** kick, drift and kick preserves

\[
 E_d(x,p)=x^TM_dx+p^TDp,\qquad
 M_d=K-\tfrac{h^2}{4}KDK\succeq (1-\rho)K .
\]

Indeed with \(x=D^{1/2}y,\ p=D^{-1/2}v\), diagonalize
\(D^{1/2}KD^{1/2}\). Each scalar eigenvalue \(\lambda\) gives
\(y'=(1-h^2\lambda/2)y+hv,\quad
v'=(1-h^2\lambda/2)v-h\lambda(1-h^2\lambda/4)y\).
Substitution preserves \(v^2+\lambda(1-h^2\lambda/4)y^2\).

For a switch write \(\delta=\|d^+-d\|_\infty\).
The gradient, pin and Laplacian give
\(\|K^+-K\|\le C\delta,\ C=5\gamma/2+m^2\).
Expanding the three factors in \(KDK\) one at a time bounds
the change of the energy matrix by \(J\delta\), with

\[
 J=\max(1,C+(h^2/4)(2BC+B^2)),\qquad
 \beta=\min(1/2,(1-\rho)m^2/2)>0 .
\]

At the same pair of arguments \(E_{d^+}\le(1+J\delta/\beta)E_d\).
Over any schedule the homogeneous product therefore costs at most
\(\exp[(J/\beta)\sum_t\delta_t]\) in energy. Monotonicity gives
\(\sum_t\delta_t\le\sum_i(d_{1,i}-\inf_t d_{t,i})\le N/2\)
for \(N\) corners. This loose finite-chart bound can grow very large.
It does not bound cumulative detector noise, load forcing, or differences
between trajectories whose decisions differ.

### Later readings on Reserve

| Prediction | Rate log score, nats | Innovation | Hand Brier | Home 0 mean \(u^2\) | Home 0 signed \(z\) |
|---|---:|---:|---:|---:|---:|
| Reserve | −42,917.127 | 1.00350 | 0.126628 | 0.95580 | 1.320 |
| Fixed full speed | −53,122.622 | 2.04667 | 0.150522 | 1.00919 | 1.279 |
| Opposite locations | −42,922.087 | 1.00387 | 0.126622 | 0.95702 | 1.161 |
| Area-weighted mean each write | −42,918.266 | 1.00366 | 0.126595 | 0.95673 | 1.182 |
| Omit \(Ld/4\) | −42,917.070 | 1.00351 | 0.126628 | 0.95580 | 1.320 |

Reserve beats fixed speed in rate score on all eight trials, opposite
locations on seven, the common mean on six and omission on four.
Omission leads by 0.057 nats overall. The common mean gives slightly
lower hand loss. The [direct displacement check](LOCAL.md) uses home
0's first edge on **all** 150 later writes. Its directional score
uses \(1-d\) in place of a binary bit, with coefficient one. For the
fixed control the auxiliary direction is always positive by convention.
None of these local residuals distinguishes the alternatives clearly.
These trials support an exposure change with the stated detector.
They give weak discrimination of its spatial form and leave the
curvature coefficient unresolved here.

## Refinement and interpretation

Let \(\epsilon_t=1-\min_i d_{t,i}\). The update gives
\[
 \epsilon_t\le\frac{(t-1)m^2}{2(\min_i\gamma_i+m^2)} .
\]
Indeed the global minimum can decrease by at most the stated one-step
amount. In this chart \(\min\gamma_i\) stays bounded below. The
cotangent stiffness identity gives \(\gamma_i\) as \(9/2\) times the
incident triangle area-weighted mean of inverse squared altitudes.
Chord lengths are uniformly bounded since the radial map on a parent
face stays away from the origin and \(R\) grows in proportion to the
subdivision count. This bounds altitudes above. Also
\(\sum_i A_i=O(R^2)\) by the number and bounded area of the triangles.

Thus for \(t=O(R)\), a fixed optical interval from the specified
opening, \(\epsilon_t=O(1/R)\). Even the additional curvature form
vanishes weakly on bounded smooth tests. Indeed
\[
 \sum_{ij}w_{ij}(d_i-d_j)^2
 =\sum_i A_i(d_i-1)(Ld)_i
 \le \epsilon_t m^2\sum_i A_i/2 .
\]
For bounded \(f\) of bounded discrete gradient energy, apply
Cauchy–Schwarz to \(\sum_{ij}w_{ij}(f_i^2-f_j^2)(d_i-d_j)\).
This bounds \(\sum_i A_i f_i^2(Ld)_i\) by \(O(\sqrt{\epsilon_t})\).
The sums count each edge once. A reserve bounded away from zero needs
order \(R^2\) writes or more with this opening. This result concerns
instantaneous low-frequency forms. It leaves long histories, accumulated
fast hand phases and convergence of the full noisy record law open.

The update uses only past reports and old neighbouring shares after
chart calibration. This gives a causal dependency rule. A physical
signal speed and a proper metric require additional calibration. The
quadratic coherent gates admit the usual finite-mode oscillator
interpretation at a fixed history. Feedback makes the unconditional
record law a sequence of conditional measurements. Positivity of a
classical form proves neither finite-dimensional quantum memory nor
a relativistic continuum reconstruction. The new memory is real valued.
For the same input bits each update is nonexpansive in the sup norm,
so absolute per-update rounding error \(\delta\) costs at most
\((t-1)\delta\) in shares and at most
\((m^2+\gamma/2)(t-1)\delta\) in potential. This leaves changes in
threshold decisions and a finite-precision record-law bound open.

## Replay

From the repository root use a fresh folder for the three generation
commands. With existing packets omit the first and remove both
generation flags. The last two readers refresh their JSON files.

~~~sh
python -m model.candidate_laws.unison_dwell.action /tmp/dwell-bound
python -m model.candidate_laws.unison_dwell.curvature /tmp/dwell-bound --generate
python -m model.candidate_laws.unison_dwell.reserve /tmp/dwell-bound --generate
python -m pytest -q model/candidate_laws/unison_dwell/test_independent.py
~~~

The [independent tests](test_independent.py) compare dense joint
densities, local half kicks on basis vectors, projector probabilities,
share recursion and the modified energy. To reproduce the additional
hand totals and the signed direct check from both deliveries use

~~~python
from pathlib import Path
import numpy as np
from model.candidate_laws.unison_dwell import action, curvature, local, read, reserve

root = Path("/tmp/dwell-bound")
for arm in (action.BOOKINGS, curvature.CURVED, reserve.FRESH):
    total = held = 0
    losses, signed = np.zeros(3), []
    for level, seed in arm:
        log, tape, signs, _ = read.receive(root / f"L{level}-{seed}")
        c = reserve.geometry.chart(log["faces"])
        r, faces = tape["rate"][:, :, 1], np.asarray(log["faces"])
        cut = len(r) // 2
        d = np.ones_like(r)
        d[1:] -= reserve.busy(r[:-1]) / 2
        if arm == reserve.FRESH:
            d = reserve.replay(c, r)
        total += np.count_nonzero(signs)
        held += np.count_nonzero(signs[cut:])
        for j, trial in enumerate((d, np.ones_like(d), d[:, c.opposite])):
            losses[j] += read.clock(signs, trial[:, faces].mean(axis=2))[cut:, 1].sum()
        e = reserve.memory.chart(log)[2][0, 0]
        delta = tape["close"][:, e] - (tape["lo"][:, e] + tape["hi"][:, e]) / 2
        g = read.matrices(c)[0][e]
        _, z = local.motion(delta, r, g, 1-d, 1.)
        signed.extend(z[cut:])
    print(total, held, losses/held, sum(signed)/np.sqrt(len(signed)))
~~~
