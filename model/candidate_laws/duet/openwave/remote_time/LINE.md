# Can an undamped line survive on a settled Duet clock?

**There is a minimum loss per cycle.** Fix any home on [Duet](../../SPEC.md) L0 and count all its questions or all its ready answers. Under the conditions below, no oscillation in a fresh response keeps constant amplitude. At a slow rate the loss per cycle of a single mode is at least about 4.7 percent, uniformly over every finite reserve budget. With at most one spare half it is at least about 21 percent. Even a combination of modes obeys a [finite test](#a-test-without-isolating-a-mode).

[Proof](PROOF.md) · [Calculation](line.py) · [Instrument checks and control](test_line.py) · [One mobile half](../DISPERSION.md) · [Zero spares](../QUIET_DECAY.md) · [Recovery with the complete record](RECOVERY.md)

The result concerns a candidate law. The final law remains open. A phase oscillator conditioned on an entire travel record and a fresh response after ignoring those records are different experiments.

## 1 · Substrate

All loads are single, all faces stable. Start with any finite number of spare halves distributed over the homes. Keep every free offer under the native lottery, with its actual settings and wait probabilities. The price distribution may change without end. Include every pattern of upper and lower hands and arbitrary allowed initial mixtures. The result uses neither a common time nor a chosen metric.

Each ready answer does two things. It advances a relative phase and gives information about the alternatives that contribute to it. Losing the answers between two measurements reduces the contrast. The local price can change how often that happens. The [calculation of the loss](PROOF.md#the-phase-cost) compares the phase and the distinguishability on the **same** encounter. It survives the fair turns of the hands, payments in both directions, missed questions and stopping at a specified observer's tick.

### Can more budget or a slower clock evade the result?

For a pole $\lambda=\rho e^{i\theta}$ of the response per mark, the [bound](PROOF.md#the-pole-exclusion) gives
$$
 \rho |\sin\theta|\le C(1-\rho),\qquad C=129
 \quad\text{or}\quad C=26\ \text{if }H\le1 .
$$
Here $H$ counts spare halves. The proof also covers alternating signs at $\theta=\pi$. For $0<|\theta|\le\pi/2$ the amplitude factor per cycle is at most
$$
 \rho^{2\pi/|\theta|}\le (1+|\sin\theta|/C)^{-2\pi/|\theta|}.
$$
As the number of marks per cycle increases, the right side tends to $e^{-2\pi/C}$. Converting both the decay rate and the angular frequency by a constant clock factor leaves this ratio unchanged. At the [hand step](README.md#a-clock-gap-without-an-input-clock-rate) $1/16$ the ceilings are 0.95251 and 0.78568 rounded up. This is a trial frequency. No pole there is assumed.

Even changing the common positive price and phase slope $\beta$ alone cannot remove the restriction at a fixed budget. This is a statement about that family of mathematical rules. In the proof replace $128c$ by $8c/\beta$ because the smallest nonzero phase magnitude before wrapping is $\beta$, and set $c=1-\exp[-\beta(3+H/2)]$. The thermal weight changes with $\beta$. The second bound in (2) is unchanged in form. Since $c/\beta\le3+H/2$, the finite constant $C=8(3+H/2)+1$ works at every $\beta>0$ for this budget. Simultaneously changing budget and slope need not preserve this last uniform estimate.

## 2a · Observer measurements and effective fields

### A test without isolating a mode

Start at a stationary mark as specified in the [proof](PROOF.md#from-matrices-to-two-actual-reports). Score the initial report between $-1$ and $1$. Ignore the next $n$ marks. Apply the same bounded detector to fresh records at every delay, again scoring between $-1$ and $1$. Include all misses. Let $g_n$ be the expected product. For instance, count a half on hand after the initial payment check and again just before the first question after the delay. No observer has to know an order on disjoint questions.

Take $N=65{,}536$ and weight the $n$th product by $e^{-in/16}$ for $0\le n<N$. The [absolute mean](PROOF.md#a-finite-bound-including-superpositions-and-transients) is at most **0.06355** at any budget, **0.01323** with at most one spare. These are inequalities on probabilities. A finite sample requires a separate error allowance. They hold even when multiple frequencies and transient responses interfere.

A supplied control starts a two-level system with a fair sharp sign on the first axis. Give it a phase of $1/16$ per mark about a perpendicular axis, with no intermediate measurement. Read the first axis again. The product has mean $\cos(n/16)$. Its weighted average has magnitude above 0.499. The test can reject this explanation of a settled signal. The control explicitly supplies an undisturbed phase and a final analyser.

### A check on the payment experiment

Use the [single lower hand at 13](README.md) with one spare, now at a stationary mark. Read the outgoing price to identify whether the home holds the half. **For this table only**, condition on holding it then. After the listed number of further marks, read the incoming price on the next personal question. The table gives the probability of holding the half again, including all departures and returns. The Fourier bound above applies to the joint score before dividing by the chance of starting with the half.

| Observer | Clock | 1 | 16 | 64 |
| --- | --- | ---: | ---: | ---: |
| 0 | Questions | .966398 | .606573 | .225225 |
| 0 | Ready | .964494 | .590231 | .211737 |
| 12 | Questions | .967689 | .617511 | .233829 |
| 12 | Ready | .964494 | .601430 | .219959 |
| 13 | Questions | .970269 | .639758 | .248812 |
| 13 | Ready | .964494 | .589797 | .207071 |

The [reader](line.py) builds the marked part from the complete offer table. It sums the intervening unmarked actions by solving a linear system on 20 possible locations and nine lower-hand coordinates. A direct count of approved outgoing payments checks all six first entries. On a ready clock the home has already approved. Every partner of 0 or 13 is upper and empty in this opening, so both give $1-6d/165$ for the first entry, with $d$ the upper floor rate. Their later predictions differ. The solver checks the transformed norm, the spectral bound and three trial frequencies. The table is a numerical calculation on the law. The [earlier archived streams](README.md#what-the-archive-can-check) have no lower hand and cannot confirm these values.

## 2b · Observer comparison

For each home choose one clock and match subsequent records by their shared events. A fresh test can include another home. These separate bounds do not synchronize their origins or establish a common lapse. A lossless rest beat in these unconditioned correlations would contradict the settled rule. Reinterpreting an angle as energy or adjusting a static clock rate cannot supply the missing contrast. A stable particle need not give this particular signal.

The [travelling sign](../free_age/README.md) moves before cancellation. The [payment inverse](INVERSE.md) uses the intervening records. Neither experiment meets the discarded-history test. A detector tracking and undoing the recorded turns, a surviving unequal load, a different memory law or a reconstruction based on other clocks requires its own test. No proper time, gravitational stress, electron identification, rest mass or change of OpenWave standing follows.

~~~sh
python -m model.candidate_laws.duet.openwave.remote_time.line
python -m pytest -q model/candidate_laws/duet/openwave/remote_time/test_line.py
~~~
