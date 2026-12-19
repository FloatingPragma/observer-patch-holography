# Can a local hand distinguish a clock turn from an electrical phase?

**Yes for a calibrated two-pulse experiment.** A particular combination
of positive-sign probabilities isolates a triplet response. It cancels
a relative phase common to the settings. A single positive or negative
sign cannot give this combination. The calculations here select
settings and check sensitivity. The [grid plan](GRID_PLAN.md) specifies
which new measurements count.

[Conditional calculation](mixed.py) · [Held preparations](PLAN.md)
· [Remote clock](REMOTE_PLAN.md) · [Full records](records/manifest.json)

## 2a · The observable

Use the eight held pp backgrounds. The decoder reads the opening
differences, contacts and orders from matching Thread deliveries at
0 and 79. The hand at 3 stays through write 20, crosses into 0 on 21,
and is measured at 0. Its reference step is $\pi/(6\log 3)$ per active
write. Select two contacts at 3 after the first write. Write $x,y$
for the actual pulse angles at 3. All its neighbours here have smaller
addresses, so the angles are $-(\mathrm{lo}-\mathrm{hi})/\sqrt{12}$.
The sign of a pulse angle fixes the comparison winner. Holding the signs
fixed lets the magnitudes vary without changing the subsequent
charges or routes. Only the first write initializes the links.

At a selected contact the [pulse](../../chime/ports.py) is
$I-P-Q+e^{ix}P+e^{-ix}Q$. The projectors $P$ and $Q$ act on the
triplet and doublet respectively. The free turns, other pulses and
link transports preserve these two blocks. For fixed other gates,
the probability of the measured plus sign therefore has the form

$$
 p(x,y)=\left|
 \sum_{j,k=0}^1 a_{jk}e^{i(jx+ky)}
 + e^{i\phi}\sum_{j,k=0}^1 b_{jk}e^{-i(jx+ky)}
 \right|^2 .
$$

A central transport phase changes $\phi$ up to an irrelevant overall phase.

In the expansion of $p$ all products between different blocks have
both Fourier indices nonnegative or both nonpositive. The coefficient
of $\exp(i(x-y))$ is consequently

$$
 F = a_{10}\overline{a_{01}} + b_{01}\overline{b_{10}}.
$$

It is independent of $\phi$. A common phase distribution independent
of the settings gives the same result by averaging. The doublet free
clock acts as a scalar and cancels too. An angle-dependent nuisance
phase, changed pulses, altered trajectories or a different analyser
could invalidate the argument. This observable tests the triplet part
of the proposed clock. It cannot alone establish universal elapsed time.

### Exactly one changed turn

Vary the rate $r$ of the single free turn between writes $t$ and
$t+1$, keeping all other turns calibrated. On the triplet this step is
$N+ZT$, where $N=n_1n_1^\top$, $T=I-N$, $Z=e^{-i\pi r/6}$.
Write $a_{10}=a+bZ$ and $a_{01}=c+dZ$. Then

$$
 F=K+b\bar c Z + a\bar d\bar Z,\qquad
 K=a\bar c+b\bar d+b_{01}\overline{b_{10}} .
$$

If the last pulse of $t$ is selected and has port 1, $NP_1=0$
gives $a=0$. If the first pulse of $t+1$ is selected and has port 1,
$P_1N=0$ gives $c=0$. In either case a nonzero remaining coefficient
gives a unique $Z$ at exact probabilities. The rate is identifiable
modulo 12 on this particular turn.

Across $t=2,\ldots,19$ and all nine slot pairs in each background,
302 choices obey at least one alignment condition. The largest
remaining modulus is **0.02623941**, on 1581003, write 11 slot 2
and write 12 slot 2. Slots start at zero. Both pulses are on edge 73,
but two other pulses intervene after the free step. The prediction is

$$
 F=(-0.01903766-0.00633452i)+(-0.01396498-0.02221454i) Z .
$$

As a null control, 1581001 write 5 slot 2 and write 6 slot 0
both align immediately against the turn. Neither rate coefficient
survives. The numerical maximum modulus is below $10^{-16}$ there.

### A rate common to twenty turns

Now vary the rate on writes 2 through 21 together. The single-turn
inversion no longer applies. Compare pulses on 2 and 20, with 18
free turns between them. Among 72 choices the largest minimum
change of $F$ against the two alternatives occurs on 1581001,
write 2 slot 2, edge 66, and write 20 slot 1, edge 64. These are
the [planned settings](GRID_PLAN.md). The underlying angles were
positive and negative respectively at home 3.

| Rate | Real part of $F$ | Imaginary part | Absolute change from 1 |
|---|---:|---:|---:|
| 1 | −0.010435 | −0.014152 | 0 |
| 0 | −0.018403 | +0.032175 | 0.047008 |
| 0.8 | −0.027913 | −0.000234 | 0.022343 |

For comparison use all sign probabilities with a **single fixed**
unknown phase in the rival, and native probabilities in the reference.
Minimize mean Bernoulli KL divergence over the rival phase, numerically
refining local minima from 120 initial angles. Use ideal angular grids
with signed magnitudes $0.05+2\pi j/n$ at each pulse. These are
design estimates in nats per binary result. They give neither observed
likelihoods nor a proof of global optimality.

| Preparation and slots on 2 and 20 | $n$ | Rival 0 | Rival 0.8 |
|---|---:|---:|---:|
| 1581001, 2 and 1 | 4 | 0.07999 | 0.01313 |
| 1581001, 2 and 1 | 5 | 0.08794 | 0.01135 |
| 1581002, 0 and 1 | 4 | 0.04989 | 0.01761 |
| 1581002, 0 and 1 | 5 | 0.07030 | 0.01864 |

The last pair maximizes the smaller estimated divergence on both
grids. The planned pair maximizes the smaller change in the
phase-independent coefficient. These selection criteria answer
different questions.

## Recovering the coefficient from actual angles

The individual Fourier indices of $p$ run from −2 through 2.
For five distinct angles modulo $2\pi$ at each pulse, define
$V(x)_{jk}=e^{ikx_j}$ with $k=-2,\ldots,2$. Each matrix is
invertible by the Vandermonde formula. Solve $V(x)^\top u=e_{+1}$
and $V(y)^\top v=e_{-1}$, using unit vectors indexed by frequency.
Then $F=\sum_{j,k}u_jv_k p(x_j,y_k)$. The function
`mixed.weights(x, y)` returns the complex weights for this sum.
The actual signed settings matter. Four equally spaced angles also
isolate the target because neither target index aliases another
index in this support. Four arbitrary points do not give that guarantee.

With independent binary draws, replace each probability by its
measured frequency. For a real or imaginary coordinate, let $w_{jk}$
be that part of the weights and $n_{jk}$ the number of readings per
pair. A simultaneous Hoeffding half-width for four coordinates at
combined 0.01 is
$\sqrt{\log(800)\sum w_{jk}^2/(2n_{jk})}$.
The five-by-five uniform grid with 32 draws per cell gives about
0.046 per coordinate. Even a real coefficient can remain unresolved
at this precision.

## Checks and limits

Run from the repository root with
`python -m model.candidate_laws.unison_thread.caps.mixed`.
The main calculation multiplies the selected path's gate factors.
A separate matrix check uses [both endpoint words](../passage/phase_check.py),
all simultaneously ready hands and direct matrix exponentials.
It checks the isolated turn, null and planned pair at three rates
and three nuisance phases on a deliberately irregular five-by-five
algebra grid. The largest difference is below $3\times10^{-15}$.
These test coordinates contribute no observations. No hand answer
is an input to the forecasts. On the [locked grid](grid.json) the
two-pulse formula agrees with all 150 probabilities computed by
the separate clock polynomial to below $2\times10^{-14}$ across
both arms and the three tested rates. The estimated coefficient
from those probabilities agrees with the analytic formula to
below $10^{-15}$.

**2b.** The pp and pm arms on this remote route have matching gates.
The cap difference is a gradient. Its phase cancels on corner loops,
and this hand never traverses the changed cut. The same conditional
probabilities for different measured cap patterns are therefore an
electrical control. A physical redshift would require identifying
the source and a change of clock comparisons against another
calibrated reference. A resolvable turn alone supplies neither.
