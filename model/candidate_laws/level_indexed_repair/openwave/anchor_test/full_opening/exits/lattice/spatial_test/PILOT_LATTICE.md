# Can the pilot correlations at 11 give an energy spectrum?

**2a · OW-03 and OW-30.** Observer 11 can predict correlations 21 pilot receipts ahead. The same measurements exclude a positive Euclidean decay spectrum on this clock, even on the blank. All three oscillatory frequencies occur in every preparation.

## Count two neighbours together

Use the [funded pilot experiment](PILOT.md) on Level 0 opening 1744. At each receipt from 0, let $a$ and $b$ indicate payments from 14 and 18 in that intake. Record $Q=(a+b)^2$. Pilot 106 gives $Q_0$. Use the first seven values to forecast the correlation sums

$$D(k)=\sum_{t=0}^6 Q_t Q_{t+k}$$

through lag 21 by cycling these values. The [reader](pilot_lattice.py) checks against the actual continuation to pilot 133. All 780 earlier starts and 76 added starts pass. This retrospective test uses the [proved repetition](PILOT_PERIOD.md). Read the [native trials](pilot.json.gz) for the added starts and controls at both priorities. The earlier starts use the signed replay. The same first seven values give different answers when 18 receives an extra unit on reaching 212 receipts.

| Start | First seven values | Predicted and measured $D(21)$ | With the late unit |
|---|---|---:|---:|
| Blank | 4 1 1 1 1 1 1 | 22 | 27 |
| (2, 10) | 1 4 0 4 1 1 1 | 36 | 18 |

Uniform weighting of the seven origins gives stationary windows within the repeating stretch. Reversal preserves the whole word up to rotation in 598 of 780 and 66 of 76 trials. All have symmetric two-point functions. Subtracting each trial's mean gives negative lag-two covariance in only 381 and 25 respectively. The following test uses the raw observations throughout.

## A reflection test that fails on every start

Write $C(k)=D(k)/7$. If each pilot step admits the same self-adjoint Euclidean transfer $T$ with $C(k)=\langle f,T^k f\rangle$, then $C(6)+C(8)-2C(7)$ is the squared norm of $T^3 f-T^4 f$. The record instead gives

$$
C(7-r)+C(7+r)-2C(7)=-\tfrac17\sum_{t=0}^6(Q_t-Q_{t+r})^2\le -18/7
$$

for $r=1,2$. Each neighbour pays four times, so the seven readings include a 4 and a value at most 1. Either stride visits the entire cycle and must cross that divide twice. The first test reflects through a pilot, the second between pilots. In the latter test the proposed positive form is $\langle g,Tg\rangle$ with $g=T^2 f-T^4 f$. These reflections use integer lags only. They assume no measured half-tick duration. An error of at most $e$ per correlation can change the first test by at most $4e$. Thus every self-adjoint transfer fit has a worst error of at least $9/14$ over lags 6, 7 and 8. This bound survives any fixed probability mixture of these preparations.

## What a wave fit can recover

For any nonconstant rational seven-word $q$, each Fourier sum $F_k=\sum_{j=0}^6 q_j e^{2\pi i jk/7}$ at $k=1,\ldots,6$ is nonzero. A zero requires the polynomial with coefficients $q_j$ to be divisible by the minimal polynomial $1+z+\cdots+z^6$, forcing constant coefficients. This applies to rational collective readings whenever they repeat in seven steps.

For $Q$, the stationary correlation matrix with entries $C(i-j)$ has Fourier eigenvalues $|F_k|^2/7$ for $0\le i,j<7$, using cyclic lags. In the reflected matrix $C(i+j+s)$, $s=0$ or $1$, reversal exchanges the two waves of each opposite pair, up to a phase. Each pair therefore contributes one positive and one negative eigenvalue of that magnitude. Subtracting the trial mean removes only the constant direction, leaving three positive, three negative and one zero. This result survives fixed mixtures because the powers add. Removing a separate mean in each trial can hide differences between preparations. The raw reflection failure avoids that choice.

A classical seven-position cycle with a uniformly chosen origin reproduces these readings. The harmonics at one, two and three turns per seven pilot receipts do not identify three particle energies. No proper duration, independently measured work of a mode or physical wavelength enters this test. Changing the sampling clock or treating the reading as a history-dependent detector requires a separate comparison.

Run `python3 -IBS pilot_lattice.py` here.
