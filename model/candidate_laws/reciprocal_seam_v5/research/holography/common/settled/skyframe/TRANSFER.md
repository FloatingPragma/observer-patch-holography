# Does the transfer advance the angular observer's modular clock?

[Plan](TRANSFER_PLAN.md) · [Reader](transfer.py) · [Receipt](transfer.json) · [Independent checks](test_transfer.py)

**2a · One unmarked circuit.** On the [registered six homes](README.md)
use v5 Level 202 job 20261216-v5-r13952-02, shot 0,
[manifest](../../../../../cloud/receipts/level202-r13952/manifest.json)
SHA-256 e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a.
These are simulated continuations. Add 1600534000 to D,B,A,C,H,J =
782,777,730,731,728,776. The [angular transfer](../sky/sky.py) sends
A,C to D,B and D,B to H,J. Verify all four destinations on separate
sharp copies. Close the route with the inverse permutation. The phase
trials take no intermediate read unless specified. No priority retries
or extra stock enter.

Use the polar reference with diagonal weights $(4,4,7,1)/16$ in D,B,A,C
order. The transported counts give $q=.499423$, $r=.751457$ and
$q r^2=.282018$ against $1/2,3/4,9/32$. By the [calibrated angular
survey](../sky/METRIC.md) the last coefficient is $A/(4\pi L^2)$.
Each of the six signed pole tests and both blank inputs has unchanged
angular statistics after return. Hence the Fisher readings and the
distribution of the [paired clock](../skytime/README.md) are preserved.

## A different clock on the same transfer

On fresh probes prepare a positive Y sign on A,C. Repeat on D,C by
routing that preparation. At return compare X and Y separately using
the same pair orientation. The D,C phase test requires the **extended**
four-label algebra, including coherences across blank and occupied.
It is unavailable to the ordinary angular reader. The reference
probabilities come from sharp preparations with the launch label hidden.
No coherence on a sharp trajectory is assumed.

On the measured support consider the hypothesis that the closed channel
advances modular phase by one common parameter $s$. With the convention
that the two amplitudes acquire phases $s\log p_i$, the signed readings
must be
$$
 (X,Y)=(\sin(s\omega),\cos(s\omega)),\qquad
 \omega_{AC}=\log 7,\quad\omega_{DC}=\log 4.
$$
Reversing the convention reverses X. Each complete swap is a permutation
up to common phase. Thus the return gives $(0,1)$ on both pairs.
A common nonzero $s$ would imply $7^j=4^k$ for positive integers
$j,k$, impossible. This exact conclusion uses the specified reference.
The ordinary AC detector alone leaves all integer windings.

In fact every unmarked word in this neutral sector preserves the sum of
amplitudes up to one common phase. If it implements the diagonal modular
action on the four-label support and empties the helpers for every input,
each basis column has only one nonzero entry. The column sums force
all four phases equal. The same exclusion applies throughout that class.

**Controls.** Four further DB turns at the midpoint give the same full
terminal channel because the exchange eigenvalue ratio is $-i$. A single
turn changes the returned AC pilot to negative Z. A sharp H read at the
midpoint preserves the entire ordinary angular detector, yet the returned
D,C pilot loses its Y contrast. A separate [CHJ phase loop](../sky/sky.py)
gives conditional X=.60059 on AC, against .6, retaining 393,230 failed
checks in $2^{20}$ trials. The detector resolves a nonzero phase.
Appointment histories distinguish the added turns, while terminal
records alone cannot count them.

**2b · What this rules out.** Suppose the full static radar time for
areal radius $3a/4$ appears as modular advance of this very channel at
central inverse temperature $2\pi a$. Then
$s=\operatorname{atanh}(3/4)/\pi=.30970$. The predicted absolute X
readings are .56683 and .41627. The unmarked returns give +.00043
and −.00188. Hoeffding over sixteen quadratures with $2^{20}$ independent
trials each gives simultaneous tolerance .00575 at failure probability
$10^{-6}$. On $|s|\log 7\le\pi/2$ the AC response bounds $|s|<.00318$
using the specified weights. Finite precision admits distant near
recurrences with no branch bound.

The angular area and return channel therefore exclude a positive radar
interval **encoded as this modular phase**. The result assigns no zero
duration to an actual trip. A stationary clock running independently
during the trip, or additional dynamical phases, would require a separate
record. No observer's elapsed time follows from the number of turns.

From the RER root run

    d=model/candidate_laws/reciprocal_seam_v5/research/holography/common/settled/skyframe
    .venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.skyframe.transfer
    .venv/bin/python -B -m pytest -q -p no:cacheprovider "$d"
