# Does a source change the return time?

**Home 0 predicts the first onward transfer in all 576 controlled
settlements.** An earlier departure can change a later reply. The
mean timing contrast averaged over transfer signs reverses when the
launch meter is recalibrated. The change between the two calibrations
comes entirely from the trials with no source transfer.

[Plan](SOURCE_PLAN.md) · [Preparation](source_run.py)
· [Local predictions](source.py) · [All timings](source.json)
· [Calibration comparison](baseline.json) · [Replay](REPLAY.md)

## 1 · One source, two meters and a moving probe

Use [guarded switches](README.md) with just one request. The response
from 6 follows two of its own writes after receipt regardless of K.
There is no coded extra hold. On the pentagon 0,4,8,12,16 put loads
$1-s,1+s$ at 8 and 12, with $s=-1,0,1$. They meet first at both
homes, become singles and record gain s at 8. The probe starts at
0 with deviation $q=\pm1$. The reserve is at 79. A launches on 3.

Each of 32 seeds supplies the same draws across both q, all three s
and three settings. In low and high, restrict first opening angles
as in the [earlier source comparison](../source_release/ANALYTIC.md).
Restrict q times the closing error on 0–16 at 2 to within 0.002 of
0.47 or 0.53 respectively. Ambient retains the ordinary magnitudes
and errors. All three settings use prescribed loads, ballot priority
for the source, reflecting walls, directed paths and local switches.
After the answer, release the controls and settle. All 576 complete
runs agree with replay, across 27,167 active writes. The delivered
records at 0, 6, 8, 12 and 79 agree for each.

The closing C on 8–12 at 1 has the same even kinetic contrast in
every matched triple,

$$
 [C(+1)^2+C(-1)^2-2C(0)^2]/24=1/12 .
$$

The [earlier phase calculation](../source_release/PHASE_PLAN.md)
rotates around the pentagon. From the minus and zero loop records
at 2 the plus setting changes the triplet and doublet traces by
$\operatorname{diag}(e^{i/9},e^{-i/6})(R_0-R_-)$ relative to zero.
The resulting change in the three outward closings at 0, toward
16,4,3 respectively, is

$$
 \frac{2}{25}(2\operatorname{Im}\Delta R_3-
 3\operatorname{Im}\Delta R_2)(1,-1,0).
$$

Across 192 triples the largest absolute errors in cost, phase and
predicted plus closing were below $4\cdot10^{-16}$, $6\cdot10^{-15}$
and $9\cdot10^{-16}$. These are numerical agreement errors with
coupled noise. They say nothing about the uncertainty of a single
noisy square as a measurement of total energy.

## 2a · One forecast local to 0

At write 2 read X and the selected outward closing $C_2$. On 3 the
launch has score $qC_2-1/2$. The next comparison, 16–12 or 3–2,
has score zero since both start single. The probe goes onward on
this write exactly if $qC_2>1/2$. The smallest observed margin is
0.002672. All 576 local predictions agree with that neighbour's
actual comparison. At X positive, with 40 trials per column, the
immediate onward counts are

| Calibration | $qs=-1$ | No transfer | $qs=1$ |
|---|---:|---:|---:|
| Low | 0 | 0 | 40 |
| High | 0 | 40 | 40 |
| Ambient | 14 | 16 | 17 |

The lower and upper settings straddle the zero-source threshold.
The opening direction from 0 toward 3 has no shift at this order.
Every X negative triple agrees on immediate onward transmission.

## 2b · Which effect survives the trip?

Let D be the elapsed active labels between A's send and receipt.
Each label advances its own clock by $\pi/(6\log3)$. Use the signed
difference $D(qs=1)-D(qs=-1)$ and the even difference
$[D(s=1)+D(s=-1)]/2-D(s=0)$. Average both probe charges within
each seed. For X positive there are 20 seeds and for X negative 12.

| X positive | Mean signed shift at B's receipt | Mean signed D | Seeds earlier / tied / later in D | Mean even D |
|---|---:|---:|---:|---:|
| Low | −0.825 | −0.700 | 11 / 4 / 5 | −0.375 |
| High | −0.825 | −0.700 | 11 / 4 / 5 | +0.375 |
| Ambient | −0.100 | 0 | 2 / 14 / 4 | +0.025 |

The narrow signed mean prediction holds. Five seeds move the other
way. Both settings reuse the same draws. The two rows give no
independent replications. X negative ties throughout on the two
narrow settings. One ambient q positive trip differs by one return
label despite the unchanged onward comparison. All per-charge
results, including ties, appear in the [tables](source.json).

The [retrospective comparison](baseline.py) checks every signed
transfer along the trip. Low and high give identical movements
at every nonzero s. With no source and X positive, switching from
low to high shortens 18 trips, leaves 17 unchanged and lengthens
five, for a mean reduction of 0.75 labels. This alone accounts
for the reversal of the even shift. In 80 comparisons matching
the entire launch write between a source and a blank, 12 trips
later diverge. D decreases four times, increases five and ties
71 times, with mean change zero. This does not exclude effects
on other routes.

The measured interaction can change a timed return. An invariant
gravitational delay cannot be inferred from this reference contrast
alone. A physical interpretation would have to separate changes
of launch, subsequent transport and clock rates, and predict an
independently calibrated comparison.
