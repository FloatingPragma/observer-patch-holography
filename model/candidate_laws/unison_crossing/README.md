# Unison Crossing

Can the field change which home captures an isolated excitation? On a
20-home sphere, reversing the prepared circulation changes the count at
home 6 from 345 to 121 in two sets of 512 launches. A second experiment
asks how often the carrier survives seven crossings. The answer depends
strongly on the apparatus. The final law remains open.

## 1 · Substrate

[Induction](../unison_induction/README.md) shows why a single
unconditional exchange cannot sense a free phase on an isolated route.
Crossing changes the gate for a moving odd spare. It retains the
[occupation, finite flux, meter and memory](../unison_induction/LAW.md).
All measurements on this page use Crossing.

Let $B(u)=(I+iS_u)/\sqrt2$ be the balanced exchange with forward
element $u$ in the swap $S_u$. Write $u$ for the character of the
incoming link and $v$ for that of the outgoing link. At a transfer use

$$
B(v)\begin{pmatrix}d_a&0\\0&d_b\end{pmatrix} B(u).
$$

The diagonal entries are the two reciprocal local pulses, with one free
turn on the side with a vacancy or double before transfer. At the flux
boundary the unpaired state gets its local pulse and applicable turn.
[Both columns](test_crossing.py) preserve norm and the divergence
constraint. One link update uses the opening corner loops and that
link's own load gain. The two halves do not require a later detector
answer. The frozen control reuses $u$ in the second half.

For a double at the lower end, put $z=(O_a-O_b)/\sqrt{12}$ for the
opening offer difference in noise units. Then
$d_a=e^{iqz-i\omega}$ and $d_b=e^{-iqz}$. The updated classical central
field $c$ gives $v/u=e^{iqc/3}$ by the block determinant identity.
The transition amplitude is $i(vd_a+ud_b)/2$. The prediction is

$$
p=\frac{1+\cos(2qz-\omega+qc/3)}2 .
$$

Reversing the direction reverses both signed terms. The idle control
removes $\omega$. The frozen control removes $qc/3$. With a neutral
carrier the field terms vanish.

## 2a · Observer measurements and effective quantum fields

### Reverse an electric circulation

The [coil experiment](release.py) puts a double at 0 and a vacancy at
16. Every other home starts single. Give 6, 0 and 16 the three highest
priorities. Set the first polarity toward 6 and keep the original
magnitude and mean. The spare moves from 0 to 6. The encounter with
16 then repairs strictly. The load always makes the trip. The detector
can instead find the carrier at 0.

The prepared field runs around $0,6,16,7,4,0$ with strength $f$.
It has zero divergence. Each of five settings has 128 separate calibration
launches. The oriented average of the five opening means measures $f$
with variance $3/5$ per launch. In order of increasing setting the means
were −6.018, −2.943, 0.070, 3.026 and 6.004. The charge line is supplied.

From opening offers and the known gain, calculate $c$ as the applied
circulation minus one and minus one third of the central loop force.
Withhold both capture answers and the electric close. Use the fixed
phase from the free gate or a separate calibration. For the latter,
maximize the conditional likelihood on 16,384 points around the circle
using 1,024 zero-coil releases. Freeze the resulting 2.613 radians
and the five measured coil settings before scoring the nonzero settings.

| Negative line | Deposits at 6 | Fixed gate expectation | Mean electric increment with one standard error | Predicted increment |
|---|---:|---:|---:|---:|
| −6 | 345 / 512 | 340.51 | −4.58 ± 0.48 | −4.22 |
| −3 | 394 / 512 | 397.35 | −2.72 ± 0.26 | −2.59 |
| 0 | 647 / 1,024 | 604.29 | −0.16 ± 0.08 | −0.17 |
| 3 | 195 / 512 | 184.15 | 1.13 ± 0.23 | 0.99 |
| 6 | 121 / 512 | 116.72 | 1.60 ± 0.46 | 1.30 |

On the 2,048 withheld launches the calibrated forecast gained 727.59
natural log units over fair deposits, 1,542.27 over frozen transport
and 3,905.78 over reversing the applied setting in the forecast.
The fixed gate gained 736.09, 1,564.82 and 3,968.75 respectively.
Every nonzero group contains hits and misses. A deterministic transfer
or a stationary carrier assigns zero probability to those records.

**The zero-coil count is anomalous.** Its excess is 3.41 standard
deviations. The [conditional count test](../unison_induction/score.py)
gives 0.000740 for twice the smaller inclusive tail. The follow-up
used 4,096 separate bookings at the same setting. It gave 2,522
deposits against 2,533.02, with a tail probability of 0.6733. On the
repeat the derived phase of 2.742 radians and fixed coil setting beat
the first calibration by 25.82 log units. The first discrepancy remains
in the calibration and the report.

The control counts below use 128 launches per entry.

| Line | −6 | −3 | 0 | 3 | 6 |
|---|---:|---:|---:|---:|---:|
| Positive | 59 | 27 | 33 | 58 | 103 |
| Neutral | 10 | 15 | 16 | 14 | 11 |
| Negative, no turn | 34 | 31 | 60 | 91 | 91 |
| Negative, frozen | 63 | 66 | 64 | 65 | 68 |

The oriented electric cut at 6 has mean $qp$. At 0 subtract the
outward sum from the load change of −1 to obtain the same prediction.
Each has variance 9 conditional on capture, with shared noise. Write
$C$ for the close on the link from 0 to 6. It has variance 3 and
mean $c-qY$ given deposit $Y$ at 6. Thus $(C^2-3-c^2)/2$ estimates
the central kinetic increment over the classical field. Its prediction
is $p(q^2/2-qc)$. The subtraction uses the calculated background.
The table reports this term in central units. The apparatus and
carrier energy budgets remain open.

### Does the same excitation survive repeated transfers?

The [shuttle](shuttle.py) uses a fresh negative carrier at 0. The
vacancy starts at 11. Route one double back and forth seven times
on 0 and 6. On the sixth report move the vacancy to 16. The seventh
meeting with the vacancy ends repair. A failed transfer leaves the
carrier on the changed single and the detector captures it there.
No second source enters. Count success only at 6 on report seven.

| Pulse magnitude after first transfer | Launches | First advance | All seven |
|---|---:|---:|---:|
| Ordinary, with prescribed polarity | 512 | 334 | 8 |
| Electric feedback | 512 | 329 | 182 |
| Feedback with reversed fringe | 128 | 67 | 0 |
| Preset from the gain alone | 512 | 318 | 270 |

For direction $s=\pm1$ the prescribed polarity gives $z=-s x$,
where $x$ is the absolute value of a standard normal draw in the
ordinary experiment. After the first report the current $c$ is
independent of this magnitude, given the past and the prescribed
gains. The conditional mean chance of advancing is bounded by

$$
a=\tfrac12(1+|\mathbb{E}\exp(2i|N|)|)=0.764133\ldots ,
\qquad N\sim\mathcal N(0,1).
$$

Integrating the two half-normal components gives real part $e^{-2}$
and imaginary part $2D(\sqrt{2})/\sqrt\pi$, where
$D(x)=e^{-x^2}\int_0^x e^{t^2}\,dt$. Applying the conditional bound
six times gives at most $a^6=0.199074\ldots$ after the first success.
This bound applies to the specified exposures and meter. It makes no
claim about arbitrary preparations.

The controller instead sets $x=s\hat c/6+\hat\omega/2$ modulo $\pi$
for the negative line. It uses the original phase calibration.
Feedback estimates $c$ by taking the opening mean, subtracting the
prior extra flux for an uninterrupted sequence, then adding the
known gain $-s$. The reversed fringe adds $\pi/2$ to the magnitude.
The preset uses $\hat c=-s$ alone. No controller learns whether the
carrier survived. The preset does better than feedback on this route
(two-sided Fisher test $p=4.04\times10^{-8}$). Ordinary pulses and
reversed feedback do worse. The comparisons share the feedback group.

## 2b · Emergent consensus universe

Homes 0 and 6 verify the delivered records independently. Home 16
joins the shuttle comparison. The pulse, prepared circuit and polarity
are apparatus choices. All clocks here count local reports or measure
relative phases. The law predicts which detector fires under these
conditions. The gain control shows why long survival on this route
alone fails to establish free propagation. No measured distance, proper
time, recoil mass or particle identification follows.

## Replay

Use the [Induction replay environment](../unison_induction/README.md#replay).
The Collider runs each load pass. Python supplies the gate, field and
measurement update. The reverse NumPy service must reproduce every
sample before it enters the score. Use fresh output directories.

```sh
python -m model.candidate_laws.unison_crossing.release "$LDC" coil 5
python -m model.candidate_laws.unison_crossing.shuttle "$LDC" shuttle 4
python -m pytest -q model/candidate_laws/unison_crossing
```

Local manifest SHA-256 values with NumPy 2.3.5 identify the following
archives. ZIP timestamps and numerical libraries can change the bytes
on replay. [Scores](score.py) compare the numerical predictions.

* The 10,368 coil releases have manifest
  `349d8866b13c37c2f51ba564a2e848c91efaf8a38e2d9af565a68425853090d7`.
* The 1,664 shuttle releases have manifest
  `21c808931f795368728fdde86cdeb924337ce1c2535ae33450b6b0d95ff79c71`.
