# Can one freely running hand predict 110's next payee?

**2a and 2b · bounded Level 202, seed 1477, q97.** Observer 110 makes the same change from 79 to 147 across three intervals. A proposed calibration gives their durations in the ratio $3:1:2$. If the hand runs freely at a fixed rate on the paper's three levels, **at least one prediction has success probability at most $4/9$**. This is sharp. The payment records give the hand changes. The duration ratios and the free motion are hypotheses tested together.

## What 110 reads

Use the [five purchases](../CLOCK.md) after 18's receipt 57 and both receiving priorities at 27. At each intake close read the gateway hand by looking at the next actual payee. This reads a choice of door retrospectively. Every endpoint in the table is a single receipt. Each line holds in all ten [books](../marks.json.gz).

| Gap | Lifetime credits at 110 | First payer | Next payee at start | Next payee at end | Proposed duration in units of $D$ |
|---|---|---|---|---|---:|
| $X$ | 15 to 16 | 79 | 79 | 147 | 3 |
| $D$ | 21 to 22 | 147 | 79 | 147 | 1 |
| $Z$ | 30 to 31 | 83 | 79 | 147 | 2 |
| $G$ | 28 to 29 | 79 | 147 | 83 | varies |

Use [the path comparison at 110's receipt 19](../pulse/RIGIDITY.md). It assumes one positive additive delay per local payment type within a purchase and agreement of path totals. With these assumptions $G/D$ takes the five values below. Pricing by directed contact instead [leaves B between 34 and 37](../CLOCK.md#why-the-duration-answers-separate). The value 36 here uses the local type premise.

## Two ways of advancing the dial

The [paper's dial](../../../../../../../../paper/executable_observer_construction.tex#L817-L880) uses a supplied reference $\sigma=\operatorname{diag}(1,3,9)/13$ and three Fourier positions
$$
 f_p=(1,\omega^p,\omega^{2p})/\sqrt3,\qquad \omega=e^{2\pi i/3}.
$$
Each credit advances the modular parameter by $2\pi/(3\ln 3)$. This carries $f_p$ to $f_{p+1}$ up to a common phase, as proved in [PayRule.Clock](../../../../../../../../Lean/ObserverPatchHolography/PayRule/Clock.lean) by `act_creditStep` and `credits_probe`. The gateway hand turns on each **issue**. For these four gaps there is exactly one intervening issue per credit, and the next payees match the credit sectors $0,1,2$ labelled $79,147,83$. The per-credit prescription gives all these advances exactly.

Test a different hypothesis. Start each interval in the Fourier position for its first payee. Let the probe evolve freely by $\sigma^{iu}$, with $u$ proportional to elapsed duration, until the second reading. Use one rate throughout the purchase, with no kicks, hidden input or feedback. Let $\theta$ be the phase advance of the second level relative to the first in **turns per $D$**. The rate, including any full windings, is unrestricted. For a gap of $nD$ the predicted chance of the observed one-sector advance is
$$
 P_n(\theta)=|\langle f_{p+1},\sigma^{iu} f_p\rangle|^2
 =\frac{[1+2\cos(2\pi(n\theta-1/3))]^2}{9}.
$$
This follows by summing the three complex phases. The calculation assumes a sharp Fourier measurement with the Born rule. The records contain payees. They supply no independent observations of such a probe.

## The sharp limit

If $P_n>4/9$, then $n\theta$ modulo one lies strictly between $1/6$ and $1/2$. Take $\theta$ modulo one. The conditions for $n=1,2$ force $1/6<\theta<1/4$. Then $1/2<3\theta<3/4$ violates the third condition. At $\theta=1/6$ the success probabilities for $D,Z,X$ are $4/9,1,4/9$.

Adding $G$ can tighten the test. Each row maximizes the **least** success probability over the four intervals. The last row also requires the same $\theta$ across purchases, an extra assumption even for one physical rate if the duration of $D$ varies.

| Purchase | $G/D$ | Best $\theta$ | Largest phase error in turns | Least success |
|---|---:|---:|---:|---:|
| A | 39 | $1/6$ | $1/6$ | $4/9$ |
| 0 | 27 | $1/6$ | $1/6$ | $4/9$ |
| 5 | 28 | $14/87$ | $5/29$ | 0.416807 |
| 14 | 31 | $1/6$ | $1/6$ | $4/9$ |
| B | 36 | $20/117$ | $7/39$ | 0.383320 |
| Shared advance | all five | $10/87$ | $20/87$ | 0.174195 |

For the exact calculation let $d_n$ be the distance of $n\theta-1/3$ to the nearest integer. The table gives witnesses with every $d_n<1/4$, hence every success above $1/9$. For $1/4\le d_n\le1/2$ success is at most $1/9$. On the remaining range it decreases with $d_n$. Thus minimize $\max_n d_n$. At a minimum the largest errors are positive and below $1/4$. At least two have opposite slopes, since otherwise a small change lowers them all. Equating such errors gives
$$
 \theta=\frac{k+2/3}{m+n},\qquad 0\le k<m+n,\qquad k\ \text{integer}.
$$
The [replay](hand.py) checks all these candidates by rational arithmetic. Only the displayed decimal probabilities use rounded cosines.

## How much memory changes the answer?

For $D,Z,X$ suppose the same prepared state starts at 79 and a fixed unitary $U$ advances by one $D$. A fixed reader must give 147 with certainty after one, two or three advances. The initial support is orthogonal to each of its first three images, since the two answers are perfectly distinguishable. Applying inverse powers of $U$ gives pairwise orthogonality of all four supports. **Four dimensions are necessary and sufficient** for these three tests. Cycle four basis vectors and label them $79,147,147,147$ in order. The different incoming payers in the records could also distinguish the starts if the reader keeps them.

For $G$ the reader needs a further answer, 83, which has no support left in that four-dimensional model. A longer cycle works on the four separate interval tests. Use eleven positions numbered from zero. Position 0 reads 79, positions 1 through 3 read 147 and all others read 83. Advance one position per $D$. Launch the short tests at 0 and $G$ at 1. All five long gaps then end at 83. These controls use fresh preparations at the starts. They make no claim about a single uninterrupted fit through the whole book.

**An independent duration test.** On those same intervals 110 could compare two independently calibrated phase advances with irrational frequency ratio. For each frequency compare the phase across $X$ with three times the phase across $D$, modulo a full turn. Agreement at both frequencies forces $X=3D$ for constant rates by [the two-frequency theorem](../../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/TwoFrequencyClock.lean). Finite precision needs a bound on winding. Such readings are absent from these books. The obstruction rules out a particular joint calibration, leaving an independent duration measurement open.

Run `python3 -IBS hand.py` here. The script checks the recorded payments, replays the path equations and verifies both cycle controls.
