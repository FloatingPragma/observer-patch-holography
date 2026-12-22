# The clock along a route predicts its final phase

**Observer 2 can distinguish two preparations whose terminal phase
answers at 13 coincide.** On the same route the chance of 2 reporting
ready on its next question changes by a factor of .939413. Across
twelve routes the clocks suffice to reconstruct all thirty signed
edge readings and to predict the phase at 13.

[Native calculation](clock_phase.py) · [Nine panels and retry](clock_phase.json)
· [Phase experiment and controls](ELECTRIC_IDENTITY.md). Run
`python -B -m model.candidate_laws.duet.openwave.clock_phase` from
the repository root. These are probabilities calculated from the
instrument. No frequencies are estimated by sampling.

## 2a · What each holder records

Use the same two launch quadratures at 0 as in the phase experiment.
At each holder, condition on reaching it by the specified transfers
and count its ready answer at the next comparison. Keep both waits
and successes in this count. Never require arrival at 13 to count an
earlier mark. Divide each ready probability by the value for the same
prefix on the blank. Call that ratio $R_k$ after $k$ crossings.
Start with $R_0=1$.

On a route of $m$ edges the last crossing is a cancellation. At 13
take the next question with 12, a reserve offer. Record its own
ready bit $Y$ and score $Y/c_t$, with $t$ its preceding terminal
tag and

$$
c_t=\sum_g |\langle g|t\rangle|^2 e^{\beta g}.
$$

The score levels are $0,1,1,\gamma,\gamma$. The two interference
tags **0 and 3 have equal gain** and are pooled. The scorer cannot
see the difference between them. Include all five tags and all work
answers. Divide the mean by the corresponding blank mean to obtain
$R_m$. Reserve the signed terminal tag difference on each launch
quadrature for a check.

## 1 · Why the same ratios predict two detectors

On this simple path let $\sigma_k$ be +1 for travel in increasing
home order and −1 otherwise. Write $e_k$ for the signed edge
before the encounter. A double crossing changes the edge to
$e_k-\sigma_k$. Its travelling price changes by
$-1/2+\sigma_k e_k$ on an ordinary move and by $1/2+\sigma_k e_k$
on cancellation. A ready filter at a changed price differs only
by an overall scalar. Every additional link factor is scalar inside
each of the two blocks and commutes with every turn and ready
filter. Earlier successful transfers therefore leave the same
normalized score weights as the blank. The product includes each
filter in order. It never resets the travelling hand.

The last crossing gives a fresh single at 13. Conditional on its
tag, its next ready probability is $c_t e^{-\beta Q_m}$. Thus
the pooled score retains exactly the price factor. Together,

$$
\log R_k=-\beta\sum_{\ell=1}^k\sigma_\ell e_\ell,\qquad
e_k=-\frac{\sigma_k}{\beta}\log(R_k/R_{k-1}).
$$

Absolute log-ratio errors below $\beta/4=1/64$ at each stage
suffice to round each edge to the correct integer. This is a
required precision for future readings. The probability checks
here use numerical agreement to $10^{-10}$ on the inferred integers.

The [independent calibration](RETURN_CALIBRATION.md) gives
$\beta=1/16$ and $\theta=5/18$. The two quadratures give the complex
contrast $z$ of the [phase test](ELECTRIC_IDENTITY.md), so the
clock makes the prediction

$$
z/z_{\rm blank}=\exp\left(i\frac{\theta}{\beta}\log R_m\right),
\qquad \theta/\beta=40/9 .
$$

The final check does not need the intervening signs. Their sum
alone is sufficient. The two calibrated numbers come from a
different preparation. Both couplings are declared in Duet.

## 2b · Where the clocks add information

The first six settings reuse the phase experiment. In three more,
start the vacancy at 12, 14 or 18 and move it onto 13 before the
face comparison. This tests a nonzero final edge in each of its
three orientations of approach. The partner is still entirely in
the upper block. The calculated complex predictions agree within
$10^{-11}$ on all 108 route and preparation combinations. Repeated
estimates of the same edge agree. For the first six settings the
floor tests recover the same thirty signs. For the other three,
the decoder recovers the single signed preliminary move.

For the two paired writings A and B, follow $0,1,2,9,18,13$.
At 2 the clock ratio A/B is $r=e^{-1/16}$ even though the
terminal contrasts agree. Now insert exactly one wait at 2 while
9 answers ready and repeat the offer. Use the first launch
quadrature. If $m$ and $w$ are B's first and retry ready
probabilities, the second moment of its initial level-dependent
ready probability is $u=m-(1-m)w$. The wait multiplies each
level's weight by one minus its ready probability. Hence A's
retry is predicted by $(rm-r^2u)/(1-rm)$.

| Reading | B | A |
|---|---:|---:|
| First | .360965209 | .339095432 |
| After a wait | .359778455 | .338082782 |

The prediction is .338082782. Keeping the old ratio gives
.337980580 and resetting gives .339095432. The test distinguishes
those accounts at the calculated probabilities. Free histories
with unobserved waits or mixtures of different writers require
their own conditioning. The result establishes a common local
work, timing and phase comparison. For OW-01, 20 and 30 an
identified electric species, distance law, independently fixed
strength and calibrated matter dispersion remain open.
