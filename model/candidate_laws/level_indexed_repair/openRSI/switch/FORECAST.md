# What N can predict from its first seven receipts

**2a and 2b · two bounded Level 202 placements.** Ask N (33358336) to predict the next signed currents that W (32670721), P (33363969) and Z (33358343) will reconstruct from their own books. At its **first** new receipt a single incoming door already beats an equilibrium prediction. By its **seventh**, N predicts every pair correctly. Each enrolled interval spans fourteen receipts at N.

The timing is local. The comparison of the four books is retrospective. No assumption about simultaneous readings, a message reaching the leaves at receipt seven or equal durations is needed to score either prediction.

## Two forecasts on one preparation

Calibrate on the [short tour](../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/records.json.gz). The three leaves match their words and form the two differences of currents in the [circulation table](../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/circulation/README.md). Call the address of the resulting pair $(A,B)$, both modulo three. The leaves get all nine addresses without N's book. N starts at $(1,1)$ on the commissioning receipt, its second lifetime credit.

1. Keep the preceding B. At the first new receipt add **one for W, zero for Z, minus one for P**. Predict that value for the next B. On the short tour the rule gets 60/144.
2. Independently, use the [fixed table](../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/replay.py) on N's word of issues and receipts from the last cut through the seventh new receipt. Its 240 prefixes each determine a unique next pair for all allowed incoming tails. Store that forecast and use its B at the next cut. The remaining seven receipts set the boundary for the next interval.
3. Score both forecasts against the leaves. Use the first command of each adjacent two-command window. Omit the last extra command from the frequencies. It too has a correct seventh-receipt forecast. There is no wrap at the end.

| Tour, counts per placement | Windows | First, B right | Seventh, both right | Pair changed |
|---|---:|---:|---:|---:|
| [Independent](../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/later.json.gz) | 2,304 | 960 | 2,304 | 1,728 |
| [Paired](../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/half_step/README.md) | 20,736 | 9,216 | 20,736 | 13,824 |

Shifting the first guess by either nonzero residue gives only 672 or 5,760 hits respectively. Always guessing the previous B gives $3/8$ on each tour. The [reader](forecast.py) uses no commands or reset labels from the two longer tours to make or score its predictions. All 729 endpoint triple frequencies in each tour agree with the [published transfer tables](../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/half_step/PROOF.md).

These are exact probabilities for the enrolled finite comparisons. The controller funds the commands and the calibration supplies the tables. A perfect finite census tests models required to reproduce that law exactly. A finite sample of an unknown stochastic law would require error bounds.

## A quantitative test at the first receipt

Suppose that at each receipt one stationary reversible Markov kernel $K$ advances a hidden description. Start in its stationary law. Require the same hidden-point readout at each enrolled cut to give the B that the neighbours associate with that cut. This correspondence is a hypothesis about the explanation. The books alone supply the ordering of the matched intervals. A forecast can use the entire history to date, including observed transitions and extra independent randomness. Given the current hidden information it has no privileged information about the future. A preselected command available to the forecaster must therefore be included in the proposed dynamics.

Let $f$ be the vector of three indicators of B minus their uniform means. Its squared norm averaged over starts is $2/3$. The measured correlations at 14 and 28, normalized by that norm, are
$$
r_1=\frac{3\Pr(B_0=B_{14})-1}{2}=\frac1{16},\qquad
r_2=\frac{3\Pr(B_0=B_{28})-1}{2}=\frac1{256}.
$$

For a guess at receipt $j$ the matching probability is $1/3$ plus the expected inner product of the centred guess vector and $K^{14-j}f$ at the current hidden point. Apply Cauchy–Schwarz. The squared norm of the latter, divided by $2/3$, is the moment of order $2-j/7$ of $K^{14}$ in the normalized spectral measure of $f$. This uses self-adjointness and an even power, allowing negative eigenvalues of $K$. Hölder interpolation between the first two moments gives, for $0\le j\le7$,
$$
\Pr(\text{correct B at }j)
\ \le\ \frac{1+2\big(r_1^{j/7}r_2^{1-j/7}\big)^{1/2}}3 .
$$

At the first receipt the ceiling is **between 0.38412 and 0.38413**. N gets **5/12** and **4/9**. At the seventh the ceiling is **1/2**, even for B alone. A symmetric ternary chain that retains B with probability $16^{-1/14}$ per step and otherwise redraws uniformly attains the bound for B at each of these dates given the two correlations alone. The test adds information to the [three-mark test](TICKS.md), which the independent tour passes. It applies to its class of state-dependent registration rules in the accepted equilibrium law as well.

## What the terminal pairs alone allow

We can drop the hypothesis of a kernel at each receipt and ask for just **two** equal reversible steps between enrolled cuts. The best possible forecaster with access to the entire middle information has the following sharp limits for **both** coordinates together.

| Constraint from the endpoints | Independent | Paired |
|---|---:|---:|
| Guess the next pair from the current pair alone | $1/4$ | $1/3$ |
| Best middle prediction in the reversible class | $(5+\sqrt7)/18$ | $1/2$ |
| N's actual prediction at seven | 1 | 1 |

Write $T$ for the measured transition on nine addresses. Given the middle point of a stationary reversible chain, the two endpoint reports are independent with the same conditional distribution $p$. Thus $\mathbb E pp^\top=T/9$. Guessing from more of the past cannot improve on the best guess given that point.

**Independent.** Write $Q_i$ for the four rank-two projections in the [transfer decomposition](../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/half_step/PROOF.md), with eigenvalues $r_i$ of $T$. For a unit coordinate vector $e_g$ at the guess, $\|Q_i e_g\|^2=2/9$ and $\mathbb E\|Q_i p\|^2=2r_i/9$. Apply Cauchy–Schwarz to each projection in $\mathbb E e_g^\top p$. The bound is $(1+2\sum_i\sqrt{r_i})/9=(5+\sqrt7)/18$. The positive square root of this T has nonnegative entries and row sums one. Use it as the middle-step kernel and guess the current address. Its diagonal is the bound.

**Paired.** Correctly guessing the pair requires guessing B, with ceiling $1/2$ by the same middle argument using only the endpoint B agreement $3/8$. This ceiling is attainable even though the positive square root of this T has a negative entry. Here is an explicit reversible model.

* Choose a uniform centre $c$ in the nine addresses. Give $c$ probability $1/2$, with no other mass at its B. On each of the other two B lines place $1/4$ distributed according to the same distribution $q$ of the A offset from $c$.
* Half the time take $q$ uniform. Otherwise take a point mass, choosing its position $0,+1,-1$ with probabilities $1/2,1/4,1/4$. Call the choice including the centre $z$, its weight $w_z$ and the resulting distribution $p_z$. The [exact products](forecast.py) give $\sum_z w_z p_z(x)p_z(y)=T(x,y)/9$ for all 81 ordered pairs.
* Give $(x,z)$ stationary weight $w_z/9$ and transition to $(y,u)$ with probability $p_z(y)\,9 w_u p_u(x)$. Rows sum to one by the uniform marginal. The weighted transition is unchanged on interchanging endpoints. After two steps the visible address follows T from $x$ alone, so all the enrolled triple counts follow too. At the middle the centre supplied by $z$ guesses the next address with probability $1/2$. The middle address $x$ alone would give only $1/9$ in this construction.

This construction allows negative eigenvalues of a reversible transition. The [test of reflection positivity between cuts](../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/half_step/PROOF.md) imposes an additional condition.

## What must happen during a change

The perfect forecast also tests descriptions far from equilibrium. Suppose the hidden description is finite or countable, with a fixed terminal readout. The next transition may depend on the entire past and on the stage. Suppose every allowed move retains a possible reverse move at every stage, with a common undirected graph of possible moves. After the first seven moves, following those moves in reverse order is a possible continuation. Its final report is the starting report. Hence any certain causal forecast at seven must equal the initial report. **Every changed pair contradicts this conclusion.** No uniform initial weights or lower bound on the positive probabilities is required.

In particular, take a continuous Markov chain on finitely many sites with reversible rates. At every positive finite duration all sites in the current connected component remain possible. The observer may choose the next duration using everything already seen, including the previous report. This cannot give the measured certainty and changes. The [general timing argument](PREDICTABLE.md) extends this result beyond discrete hidden descriptions and explains why waiting *until* a selected answer arrives can escape it.

For a stationary finite Markov chain with a fixed kernel the result is quantitative even without detailed balance. **At least 8/21 of paired transitions per receipt, or 3/7 for the independent drive, must lack a possible one-step return** in any such exact explanation. These fractions refer to the proposed hidden dynamics. No observed transfer is undone.

To prove this, denote the visible pair at receipt $i$ by $X_i$. Stationarity and a perfect causal prediction imply that the hidden point at any receipt determines the visible pair seven receipts later almost surely. If $X_i\ne X_{i+2}$, every edge traversed from $i-6$ through $i$ (indexed by departure) must be one-way. For an edge departing at or after $i-5$, insert an excursion across the two-way edge and immediately back, then follow the original path to $i$. For the incoming edge departing at $i-6$, go from $i-5$ to its predecessor and back first. This gives a different possible answer at $i+2$ from the same point at $i-5$.

A change over fourteen receipts requires such a two-receipt difference at one of seven offsets $0,2,\ldots,12$. A run of $L$ consecutive one-way edges can account for no starts if $L<7$, at most seven if $L=7$, and at most $L+6$ if $L\ge8$. Indeed the eligible difference indices form an interval of $L-6$ integers and each offset shifts it back by at most 12. In each case the number of starts is at most $7L/4$. Count starts from 6 through $m$ on the edges from 0 through $m+12$, take expectations and let $m$ grow. The probability of a changed pair is at most $7/4$ times the stationary fraction of one-way edges.

This factor is sharp if we impose just perfect forecasting and the change probability. Take two regions labelled 0 and 1. In each region walk on a line from 0 to 6, stepping right with probability $p\in(0,1)$ and otherwise left, with a self-loop instead of a left step at 0. A right step from 6 starts a directed path of eight edges to site 0 in the opposite region. Its seven interior sites retain the departing label. The next seven-step label is always determined. Successive label changes are at least fourteen steps apart, so the chance of a change in fourteen steps is fourteen times the stationary arrival rate. The one-way fraction is eight times that rate. As $p$ runs from zero to one, the change probability varies continuously with limits zero and one. This control need only fit the change fraction. It makes no claim about the full nine-address counts.

**Scope.** A driven command sequence can carry its answer forward. A delayed report of an earlier measurement, a changed readout, an oriented internal clock or a stopping rule can also violate a hypothesis. The tests distinguish specified physical accounts of the same records. They establish neither an autonomous oscillator nor quantum coherence or a gravitational timescale.

Run `python3 -IBS forecast.py` here.
