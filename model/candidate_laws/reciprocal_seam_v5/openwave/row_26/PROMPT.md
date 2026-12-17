# Can the clock and first return describe one exterior?

**OW-26 and OW-27 · 2a → 2b.** The [receiver clock](ARRIVAL.md)
gives an exact inverse-distance change in its squared rate. A
return experiment detects a problem with interpreting it as a
gravitational clock. On either guide, with increasing or decreasing
radii, those rates and times cannot both be the static clock and
radial light readings of a Schwarzschild, de Sitter or
Schwarzschild–de Sitter region with nonnegative mass. This result
applies to these two instruments on the law.

[First plan](ECHO_PLAN.md) · [Tagged paths](prompt.py) · [Counts](prompt.json)
· [Second plan](RULER_PLAN.md) · [Two launches](ruler.py)
· [Counts](ruler.json) · [One launch proof](logconvex.md)

## How the source measures a return

Use the same [registered contacts, ranks and exterior](ARRIVAL.md)
on fresh copies. Omit the parked single. At 0 launch toward contact
$r$. Require the record of every outward turn, an inward answer at
$r$ on its first visit and a straight return. Match the source's
**incoming** record at 0 before another exchange. Occupancy alone
cannot identify the mirror. Count failures, including a refusal at 0.

On each path the appointment gaps for a step and its reverse sum
to one full repeat of the source contact. Count all appointments
there, even empty ones. Every tagged prompt path therefore takes
$J_r=r$ additional source writes. A detour costs at least one more
appointment. The probability is $2\alpha/4^r$ per launch since
all $2r-1$ turns after departure are fair. A late successful trial
does not lengthen the flight of that particular signal.

With $\alpha=1/2$, 4116 and 4053 out of $2^{20}$ launches respectively
give the matched return at four appointments. At the furthest guide
station 24 do so at eight. These counts sample the direct path at
each native turn. [The check](test_prompt.py) uses the two actual
schedules. It tests path support and timing. The frequencies are
simulated follow-ups, separate from the receiver clock data.

## What a common geometry would predict

Suppose static clocks report squared rate $F$ up to one positive gain,
the interval in source appointments is proportional to elapsed time,
and the prompt trip follows radial light. In the areal chart

$$
ds^2=-F(a)\,dt^2+da^2/B(a)+a^2d\Omega^2
$$

a radial return has time difference proportional to
$\int da/\sqrt{FB}$. A fixed reflection delay cancels. For $B$
proportional to $F$ this is proportional to $\int da/F$.
The static chart and the identifications with these two banks
are hypotheses. See the [relativity notes][rel] for the usual
Schwarzschild geometry.

Assume only that $F$ is nondecreasing on intervals 1–2 and 3–4
in this proportional case. For equal areal widths, the ratio of
their optical durations is at least $F_3/F_2=10/9$ for the sharp
launch. Even giving the raw rates their simultaneous error bands
leaves a lower bound above 1.05. Both prompt increments are exactly
one appointment.

### Can a different ruler repair the mismatch?

For a single launch one may choose $da/dx$ proportional to $F(x)$
in contact units $x$. Keep an otherwise arbitrary increasing ruler
common to two launches. Write $w=(a_4-a_3)/(a_2-a_1)$. Equal
prompt increments imply

$$
 F_3/F_2\le w\le F_4/F_1.
$$

Indeed each width divided by its interval's largest or smallest $F$
bounds the same optical integral from below or above. The gain may
differ between launches.

Just before contact 0 acts, supply amplitudes $(2,\pm i)/\sqrt5$
on orders 40,04. Their [exchange-energy spectra](SOURCE_PHASE.md)
are identical. The first turn gives $\alpha_+=.9$ and $\alpha_-=.1$.
The positive sign requires $w\ge14/11$. The negative sign requires
$w\le13/12$. Here are the bounds after propagating .005 errors
on **raw rates** through each ratio.

| Path | Positive lower bound | Negative upper bound |
|---|---:|---:|
| Ten homes | 1.22984 | 1.11812 |
| Fork 204 | 1.23439 | 1.11517 |

The [interval checks](test_ruler.py) round outwards before the
comparison. For the 18 clocks and 58 binary fractions at $2^{20}$
attempts per comparison, the [same method](ARRIVAL.md#timing-and-uncertainty)
gives a joint failure bound below .00025. The exponential tilt
for the slowest clock is .0014. The extra reading at six intervals
uses fresh copies after seeing the first four. The earlier draws
are unchanged.

### Can the radii differ between launches?

[Four stations on the positive launch alone](logconvex.md) exclude
the three proposed vacuum geometries on **either orientation** of a monotone areal ruler,
even with .005 raw-rate errors and 3% travel-interval errors.
No common ruler across preparations enters that result.

It matters which geometry is tested. For example, put $a=r$,
$F=1-\alpha/a$ and $B=k/F$ for any positive constant $k$ on the
measured band. The squared rates fit and radial optical increments
are constant. This alternative need not be vacuum. Independent
transverse area and radial distance measurements could distinguish
it. The parked clock and the unoccupied mirror use different
apparatus on separate copies. Their common physical interpretation
requires evidence. A [matched oblique comparison](alternative.md)
separates the two alternatives at the proposed resolution.
[Signed directions](../row_27/AIM.md) meet the detector angle bound,
but the [tested branches](../row_27/bearing_candidates.md) share one
near response. With
a [variable mass profile](enclosed.md), even a fixed ruler and
positive active density leave the cosmological term undetermined.

## What remains for gravity

An initially resting radial geodesic in the chart above satisfies
$d^2a/d\tau^2=-BF'/(2F)$ by the radial geodesic equation with
proper time $\tau$. With $B=F$ and a physical profile
$F=1-\alpha/a$, one would predict $-\alpha/(2a^2)$.
Two end readings alone would give an interval average under this
radial law. [Lean](Arrival.lean) proves the last algebraic step,
the optical endpoint comparisons and the conflict between the two
launch bounds. The [one-launch argument](logconvex.md) and the
metric derivation are mathematical arguments outside that file.

Here $\alpha$ measures departure. Neither an independently weighed
mass nor a common gravitational field on the two banks follows.
The [source and flux tests](README.md) still require the same
physical rim and an independent source. The next discriminating
comparison is to keep the receiver, preparation and timing procedure
fixed while changing a measured source, and require the same metric
to predict a transverse bearing and a flight delay. A one-dimensional
line cannot test bending.

## Replay

From the RER root, the tests regenerate the stored simulated receipts.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model/candidate_laws/reciprocal_seam_v5/openwave/row_26
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true "$p"
(cd Lean && lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam_v5/openwave/row_26/Arrival.lean)
~~~

[rel]: https://ocw.mit.edu/courses/8-033-introduction-to-relativity-and-spacetime-physics-fall-2024/mit8_033_f24_lec_full.pdf#page=158
