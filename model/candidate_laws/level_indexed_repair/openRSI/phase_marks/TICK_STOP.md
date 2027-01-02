# How can 10 stop a copy before knowing when a payment will finish?

**2a and 2b · OW-26/27 calibration · bounded Level 202, opening 1486.** Observer 10 can choose a tick in advance and intervene if the payment is still running. A tick that comes too late scores zero. With a random clock phase and the weights below, the expected score measures a **time integral** even when the eight payments take different, unknown durations. A stop may change or prevent the next payment. The test never waits for a later answer on a stopped copy.

The [signed records](RESETS.md#from-signed-records-to-the-one-bit-test) supply the gates. The tick source, parity operation and energy meters are proposed instruments. The records contain no such energy readings. The [replay](tick_stop.py) checks the gates on 144 histories and uses synthetic controls for the sampling and error calculations.

## What opens and closes the gate

Use the 104 contrast with 10 funded. Give all 103 additional units after first clearance and before the first service of the segment. Count signed entries from one in this segment. Use repeat copies of a **single** preparation, with priority fixed. Validate each priority separately.

| End entry $k$ at 10 | 21 | 48 | 75 | 98 | 117 | 125 | 148 | 175 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Open after entry | 18 | 45 | 72 | 95 | 114 | 122 | 145 | 172 |
| Change of odd bit | +1 | −1 | +1 | −1 | +1 | +1 | −1 | +1 |

At the opening, a receipt followed by issues to 3, 23 and 42 certifies a completed triple. The initial 104 and the signed prefix give the balance. It is at least four, so another full triple is possible. On the undisturbed records the next service at 10 completes at $k$, with the same three issues and no intervening receipt. Thus the next parity is opposite. The eight intervals have disjoint interiors in [seven round trips at 40](FALL.md#what-the-records-establish).

No other observer's entry lies strictly between these two completions **by recorded causal order**. A path back into 10 would require an incoming receipt. In particular the gates give no physical date inside the service.

Require reproducible undisturbed intervals, a local signal of completion, and a noninvasive way to arm and disarm the sampler. The physical gate must coincide with the interval being priced. An unexpected receipt, extra grant or missing signal on the undisturbed protocol challenges that identification. Do not select trials by whether later postings match the archive.

## Pick a tick before the service

1. Choose one of the eight rows uniformly. On matched copies arm after its opening. The earlier balance identifies the target parity. Only the sampler uses the row and tick index. Keep the detector fixed.
2. Let the candidate ticks after opening be $t_j=(j-1+U)\delta$ for $j\ge1$. Use a fresh uniform $U$ on $(0,1)$, independent of the experiment. The period $\delta>0$ must be common in the time units conjugate to the energy measurement. Its numerical value can be unknown. Skipped ticks have no effect on the source.
3. Independently select $K$ with probabilities $p_j>0$, for example $p_j=1/[j(j+1)]$. If the gate closes first, score zero. Otherwise intervene once at tick $K$ and record a matched treatment-minus-sham reading $Y$ divided by $p_K$. Retain every draw. Gate ties can be assigned zero and have probability zero in this model.

The controller needs the opening, tick count and whether completion has already occurred. It need not identify a fractional position in a service, predict a clearance, or wait for a future receipt. An independent stationary oscillator with randomized offset is an extra physical premise. A count of issues or kernel steps does not provide one.

On row $i$ let $\tau_i$ be the undisturbed duration and $f_i(t)$ the conditional mean of the matched reading at time $t$, including any common meter gain. Assume the sampling choice does not alter this response before intervention. For integrable readings with finite integrated absolute first moment the mean score is

$$
 M=\frac18\sum_i\sum_{j\ge1}
 p_j\int_0^1 \frac{\mathbf 1_{\{(j-1+u)\delta<\tau_i\}}}{p_j}
 f_i((j-1+u)\delta)\,du
 =\frac{1}{8\delta}\sum_i\int_0^{\tau_i}f_i(t)\,dt .
$$

Each tick accounts for one strip of elapsed time. This implements the weighting in [the phase-work comparison](PARITY_WORK.md) up to a common factor. The [equal interval lottery](SAMPLING.md) instead samples uniformly inside the chosen interval, returning interval **means**. Its pooled sign test uses an energy ceiling on each interval. With the tick weights the sign applies directly to the sum of integrals.

## A check at 10 and a prediction for 19

Keep the [matched preparations, unitary evolution and immediate work measurements](PARITY_WORK.md#keep-the-same-eight-intervals). In particular compare energies with the generator and subtraction held fixed through the operation. A bill for operating the sampler is a different quantity. Let the common positive gain be $b$ and form the minus-quarter-turn score minus the plus-quarter-turn score on the target parity as in [the phase test](PARITY_WORK.md#a-second-comparison-with-no-adjustable-scale). For a single row, before the row lottery, its expected contrast is

$$
 J_{H,i}=\frac{2b\hbar}{\delta}\Delta p_i ,
$$

where $\Delta p_i$ is the increase of the target probability. Thus **all eight expected contrasts agree for certain endpoints**, even for unequal durations. Repeating with the turn always on odd gives one quarter of the pooled directed contrast, since five rows contribute positively and three negatively. These checks need a positive denominator and the same gain and period across rows. The [two-meter action bound](PARITY_WORK.md#a-lower-bound-using-only-the-part-that-gravitates) also transfers because all its score means acquire the same factor.

For the one-meter test, take $Y$ to compare an unread projective parity measurement to a sham. Let $P$ project on odd, $J=I-2P$, and let the positive enclosed excitation $A$ differ from the complete generator $H$ by a term commuting with $P$. Write $E=\langle A\rangle$, $R=\langle JAJ\rangle$. The mean reading is $b(R-E)/2$. If $M\le0$, then $\sum_i\int R\le\sum_i\int E$. The commutator gives $\hbar|d\langle P\rangle/dt|\le\sqrt{ER}$. Cauchy–Schwarz over the disjoint intervals gives

$$
 \mathcal A=\sum_i\int E\,dt/\hbar\ \ge\ 8(1-2\epsilon)
$$

for endpoint error at most $\epsilon<1/2$. A [remote parity-changing drive](COVERAGE.md#a-control-which-breaks-coverage) can defeat the one-meter inference.

With certain endpoints, [integrated mass coverage, the tangential pilot and the same static spherical comparison](PARITY_WORK.md#keep-the-release-at-19-out-of-the-fit), this predicts $T>32.8\,\ell$ and $gT^3\ge7056\,\ell^2$ in light-speed units, $\ell^2=G\hbar$. Here $T$ is the duration at 40 from receipt 1 to 22 and $g$ is the initial inward acceleration inferred by short ranging at 19. The covered action is on the undisturbed preparation. The geometry, energy identification, clock conversion and optical readings remain open.

## Finite trials and the missed tail

Use a fixed cap $L\ge1$ and positive probabilities on the first $L$ ticks summing to one. Uniform selection minimizes the largest inverse weight. An uninterrupted sham copy of row $i$ counts all $N_i$ candidate ticks before completion. Let $M_L$ be the capped mean. If $|Y|\le W$ at every possible stop, including omitted ticks, the same strip calculation gives

$$
 |M-M_L|\le W B_L,\qquad
 B_L=\frac18\sum_i\mathbb E (N_i-L)_+ .
$$

This controls late work of either sign. A saturating meter needs a separate calibration of missed signals. The score bound alone cannot certify that the meter reads the required energy difference.

**Pilot option.** With reproducible $\tau_i/\delta$, the count $N_i$ is either the floor or the ceiling of that ratio. Its mean equals the ratio. One uninterrupted pilot count on each row therefore suffices to choose $L=1+\max_i N_i^{\rm pilot}$ with zero missed tail. Use fresh copies after fixing the cap. This is a guarantee from reproducibility and tick regularity. Finite pilot data alone cannot establish either assumption.

**Smaller cap with a confidence bound.** Fix $L$, the lottery and trial counts before validation. Use $m$ independent uninterrupted shams per row and $s$ independent scored trials with fresh row, phase and tick draws. Let $\bar Z$ be the average of $(N_i-L)_+$ over all $8m$ shams, $\bar Y$ the average inverse-weighted score including zeros, and $p_*=\min_{j\le L}p_j$. For any $u,v>0$, except with probability at most

$$
 2\exp[-s u^2p_*^2/(2W^2)]+\exp[-16m v^2],
$$

the target $M$ lies within $u+W(\bar Z+v)$ of $\bar Y$. Indeed the score lies in $[-W/p_*,W/p_*]$. Each excess count on a given row has range of width at most one, even though its location is unknown and differs between rows. Apply the two-sided Hoeffding bound to the scores and the one-sided bound to the stratified sham average. These bounds follow by bounding the second derivative of each log moment generating function by the squared range width divided by four, its variance bound under exponential tilting. Independence, exponential Markov and optimization give the stated exponents.

For illustration set $W=1$, choose uniformly between two ticks, take $s=4000$, $m=100$, $u=0.10$, $v=0.05$. The failure bound is $2e^{-5}+e^{-4}<0.05$. A hypothetical $\bar Y=-0.25$ and 20 total excess ticks on 800 shams give an upper limit $-0.075$, enough for the sign test before systematic errors. This example uses synthetic readings. For several contrasts allocate the error probability across the required means, propagate joint intervals and include meter and sampling biases before pricing any work.

If durations fluctuate, neither the pilot guarantee nor the unit range for the tail follows. A separately certified $N_i\le N_{\max}$ permits the same tail bound with $v$ multiplied by $(N_{\max}-L)_+$ for independent shams of the same population. A result for a mixture of different undisturbed histories would still need its own coverage argument.

**Controls.** In period units let the reading be $-1$ for the first period and $+2$ for the second. The integral is positive. Dropping the inverse weights with $p_j=1/[j(j+1)]$ makes the mean negative. Cutting off at one tick also gives the wrong sign without the sham tail. A fixed tick phase can miss an entire quarter-period pulse. Run **python3 -IBS tick_stop.py** to check all three failures, the gate correspondence, the unequal-duration test and the numerical confidence example.
