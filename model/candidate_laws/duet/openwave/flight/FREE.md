# Read a travelling phase on free pairs

**The sign starting at 0 reached its opposite in all 128 launches.
It moved first in 127.** The predicted work and tag probabilities
agree with the native terminal instrument at all 20 receiving homes.
The actual 128 tags favour including the whole journey over reading
just the final exchange. Counting moves with a fitted phase offset
comes close on these draws.

[Launch](launch.py) · [Local records](launch.json.gz) ·
[Reader](read.py) · [Results](read.json) · [Finite algebra](Transport.lean)

## 2a · What travels?

Start with the [polarization experiment](../frames/FREE.md) at 0 and
13. Give every home 17 reserve halves and every edge zero. Put
$t=+1$ for a double at 0 and $-1$ for a vacancy, the opposite at 13,
singles elsewhere. Change one hand. At 0 launch
$(e_0+u e_3)/\sqrt2$ with $u$ uniform on $1,i,-1,-i$. All others
start at $e_4$. Alternate signs beginning with a vacancy. Draw every
question, setting and answer under the [ordinary rule](../../SPEC.md).
No trial was discarded. Run through settlement and deliver the local
reports. There is no claim of a uniform stopping time.

Follow the sign from 0 through its ordered questions. Its current
holder adds a tick on ready, including a departure or a failed joint
question. After movement count the next question at the new holder.
Across the trials these lists contain 20,130 questions, 14,502 ticks
and 2,139 odd moves. On the final comparison the hand crosses once
more as the two signs cancel. The observer who held the opposite
sign reads its work and phase. No whole-sphere time is needed.

## 1 · Reduce the record

Let $m$ count odd moves before cancellation, $r$ the reserve label
in halves and $B$ the net change in that label on nonmoving
questions at the current holder, including face credits. Read
$r_{\rm out}$ at the **receiving** single after cancellation.
The [phase calculation for two probes](../ROUTE_PHASE.md) simplifies
to one integer on this preparation,

$$
 I=t\,\frac{r_{\rm in}-r_{\rm out}+B+1-m}{2}.
$$

Indeed, if the lower home gains $f$ on an incoming edge $e$, each
odd move changes the carried label by $-1-2ef$ and the final exchange
by $1-2ef$. Thus $I=t\sum ef$ including the last crossing once.
[Transport.phase_index](Transport.lean) checks the sum. The
[local calculation](BILLS.md) explains why a phase determined by
signed bills is indistinguishable from direct coupling to the edge.

For this sign the relative multiplier of doublet against triplet
is $z=\exp(i\theta I)$, using $\theta=5/18$ calibrated at [9–18](../WORK_PHASE.md).
The operator coefficient is supplied by Duet. Signs and angle use
the same convention in both experiments. The multiplier commutes
with every readiness filter and port turn. The newly single home
on an odd move measures the other hand. The opposite sign stays
in the upper doublet until the meeting. The joint strict operation
therefore contributes a relative minus on the travelling doublet.
The [prefix argument](../frames/RELATIVE.md#2b--can-the-width-of-the-path-detect-the-same-thing)
gives identical route weights for the four launch phases, including
waits, movements and the location of the meeting. Stop this argument
before the terminal phase measurements.

## 2a · Predict what the receiving home reads

Using $u=1$, apply the known [filters and turns](../../SPEC.md)
on the recorded questions through cancellation, including the
relative minus but omitting all link angles. Normalize the result
$v$. Ready filters lose their price dependence on normalization.
Wait filters require the reserve at the wait. With $\phi_h=1$ for
even receiving homes and $i$ for odd ones, write

$$
 c=2\eta\,\overline{\phi_h v_0}\,v_3,\qquad
 \eta=(2+2\sqrt{22})/15,\qquad
 C_u=P(0)-P(3)=\operatorname{Re}(u c z).
$$

Here $\eta$ is the overlap of the [work filters](../STRICT.md).
Direct projection of $v$ with its doublet multiplied by $uz$
gives all 15 work and phase probabilities. The largest absolute
difference on 512 conditional tables is below $6\,10^{-14}$
at the stored precision. There are 128 actual histories. The
[terminal instrument](../../quantum/instrument.py) sums every
joint outcome on each prefix for each of the four equivalent
launches. The actual sampled branch also passes a check against
the sequential executable. No extra rotation is applied in the
physical protocol.

For fixed $I$, average $2\bar u\bar c\, C_u$ over the four settings
and sum over routes. Divide by the sum of $|c|^2$. This recovers
$z$ even with a setting-independent additive contrast bias.
[Transport.recover](Transport.lean) checks the identity for arbitrary
common nonnegative route weights and a nonzero denominator. There
are 35 observed indices from −22 to 26. At $I=14$ the denominator
is only $4.26\,10^{-18}$ and rounding alone gives about .000020
error in the complex estimate. [Resolution varies strongly](BALANCE.md).

### Could the extra phase depend only on elapsed ticks?

After the specified turn and clock correction, suppose two routes
have a common multiplier. For each launch contrast accurate to
$\epsilon$, the complex response reconstructed from two quadratures
has error at most $\sqrt{2}\epsilon$. The two estimated multipliers
can agree only if
$\sqrt2\epsilon(1/|c_1|+1/|c_2|)\ge|z_1-z_2|$.
Here are three pairs picked after inspecting the calculated tables.
Each bound concerns at least one conditional contrast.

| Histories, zero based | Same data given to the rival, including sign | Indices | Minimum error |
| --- | --- | --- | ---: |
| 21 and 73 | 38 ticks | −2, 0 | .08250 |
| 100 and 126 | Both endpoint prices, other credits and terminal refund | 1, 6 | .14794 |
| 19 and 67 | Receiver 10, last edge, setting, end price and refund | −4, 0 | .03246 |

Each row tests only its stated reduction. In particular the first
pair can have different waiting records. A clock with a separate
advance on paid movement is still possible.

## Score the actual tags separately

Only tags 0 and 3 distinguish these phase models. Given one of the
two, their probabilities are $(1\pm C_u/(|v_0|^2+|v_3|^2))/2$.
Other tags contribute zero to the log likelihood ratio. There were
86 informative draws. A separate numerical resolution check draws
16 more tags independently from each of the four conditional
distributions on each prefix. These are **8,192 conditional draws**,
of which 4,977 were informative. They reuse the same 128 trajectories.

The table gives the full prediction's log likelihood gain in nats.
The fitted columns give lower bounds after allowing each rival a
complex factor of modulus at most one **per sign**, with both phase
and attenuation chosen on the scored data. For a trial point $x$
in the unit disk, concavity bounds the maximum log likelihood by
$\ell(x)+\|\nabla\ell(x)\|-x\cdot\nabla\ell(x)$. The reader iterates
until the gap is below $10^{-7}$ before rounding down.

| Rival index | Free | Free, fitted | Conditional | Conditional, fitted |
| --- | ---: | ---: | ---: | ---: |
| Zero | 4.81 | 2.44 | 147.32 | 91.26 |
| Final crossing alone | 5.06 | 2.91 | 130.10 | 80.26 |
| Omit the count, $I+tm/2$ | 6.60 | 2.75 | 253.51 | 99.07 |
| Count alone, $-tm/2$ | 1.34 | .65 | 57.43 | 17.50 |
| Reverse the phase, $-I$ | 5.65 | 4.30 | 266.55 | 169.84 |

Omitting one informative history, 29, reduces the fitted count-only
advantage for the full model to about .0021 nats. These are sample
scores. The conditional draws test instrument resolution under Duet.
They supply no extra free histories or physical measurements.

**2b · Scope.** The handoff count can carry a phase per move
after a change of price reference. It has no independent conversion
to distance. The [six range comparisons](../frames/STAR.md) and
the [rest clock assumptions](../../../../../Lean/Geometry/InternalClockRestFrequency.lean#L427)
still require independent physical calibration. A prepared phase
and its later motion do not by themselves give a self-starting rest
clock or a matter-wave dispersion relation.

### Archive format

Each entry stores sign, launch quarter, the holder's questions,
terminal work index and tag, an audit list of $ef$, the conditional
tables and the additional draws. Questions store proposal type,
contact, choice, ready bit, outcome, exchange bit and the two carried
price labels. Codes are in [the shared reader](../calorimeter/flight.py).
The audit list and native tables are withheld from the forward prediction.
