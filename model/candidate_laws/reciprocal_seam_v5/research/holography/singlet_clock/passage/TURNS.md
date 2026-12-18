# Can the receivers recover the missing record counts?

**2a · Yes on this guide.** The two leading charges carry
a phase that counts the electric price over the links between
them. The intermediate homes report how long they are neutral.
Together those readings give the gap in matched records at
each of nine stops. For the last pair, 36 price increments
minus 20 intervening neutral records give 16. The individual
clock comparison has a turn ambiguity. Calibrating on a
longer local interval and comparing both electric settings
resolves it here on 0 through 1,024.

[Plan](TURNS_PLAN.md) · [Flight and apparatus](PAIR.md)
· [Additional references](reference.json) · [Turn reader](turns.py)
· [Local questions](reference.py) · [Checks](test_turns.py)

Use the [same registered preparation and homes](README.md#who-compares-which-records).
The 360 flight comparisons are the same simulated counts.
This is a further analysis of those records. The additional
reference questions use fresh copies at the sender.
The instrument supplies the isolated comparisons of the
other links during each reference wait. The two orientations
have the same charges in total, so the other exchanges and
outside prices preserve their relative phase.

## Separating turns

Compare the local reference with no extra price count,
one extra and 1,024 extra. Call their complex conditional
means $A,B,C$. Take $s=\arg(B/A)$ and
$r=\arg[(C/A)\exp(-1024i s)]$. If the sum of the angular
errors of $C,A$ plus 1,024 times those of $B,A$ is
less than $\pi$, a consistent long reading can differ from
the short extrapolation by only the principal residual.
Check that $r$ fits that bound. The common phase increment
then lies about $s+r/1024$ with half width
$(\epsilon_C+\epsilon_A)/1024$. This assumes a repeated
fixed price during the supplied local waits. The reader
rejects an ambiguous turn or inconsistent calibration.

Treat each initial layout separately. Intersect the ten
delay intervals at a common electric setting. Test another
local wait against the resulting calibration. Each layout
and setting returns the held value **137** alone.

For a fixed receiving pair compare the ten different
sender delays at that layout and offset. A common shift of
their phases is the hypothesis under test. Rotate each
flight mean back by its own measured reference angle.
Weight by the observed hit counts and divide by their
sum. The true rotated means have positive, possibly
different magnitudes and share an angle within the
largest reference error. Their average lies within the
same angular sector. Conditional on the reference draws
and hit counts, use the [bounded signed mean](PAIR.md#sampling-and-replay)
with the total number of hits. The signed responses
can have different expectations. Keep all integers from
0 through 1,024 whose phase predictions fit the angular
allowance including calibration error.

At offset zero the last pair permits both 36 and 757.
At offset one it gives 36 alone. The acceptance of both
electric settings as clocks for the same exposure follows
on this first-arrival history from the [crossing calculation](PAIR.md#why-the-far-pair-carries-the-response).
At every distance the intersection is unique. The two
initial layouts return the same answer independently.

## Which contacts enter the correction?

As an additional control, hide the order of the nine flight
batches. A comparison of success fractions identifies both
the number $m$ of forward moves per charge and whether the
leader had to stay at a later contact. No phase fit enters
this step. Use the same calibrated Collider columns as for
the [stay correction](PAIR.md#which-interval-does-the-phase-measure).

For a fixed orientation let $p$ be the product of the
two move probabilities in one shift and $q$ the probability
of the leader staying. The ratio of flight to reference
acceptance lies between the two orientation values of
$p^m q^b$ for $b=0,1$. This follows by weighting the two
input populations. Their coherence cannot affect the total
acceptance. Test both choices for every $m=1,\ldots,9$.
Use the lower flight fraction divided by the upper reference
fraction and conversely. Exactly one choice survives in
each batch. This inference uses the two-charge front model
and calibrated success rates. More general loss laws can
confound distance with attenuation.

## Independent count of the separation

On separate copies each home from seat 8 through $7+m$
asks only when it is occupied by a charge. Begin with
its first occupied reading, possibly its initial one.
Count the next uninterrupted stretch of neutral readings,
stopping at the next occupation. Send only the length.
On the longest comparison, homes 1114, 1115, 1113, 790,
796, 785, 1106, 1118 and 1119 respectively report

    2 1 3 3 1 1 3 3 3.

To check the effect of this extra measurement, enumerate
all possible stays and moves of the leading two occupied
positions on each successive set. The counts come from
the resulting binary records. At the earliest arrival of
each pair there is exactly one history on these positions.
A trailing charge cannot enter any monitored gap without
passing the second occupied rank. On the full release all
paths contributing to success therefore give identical
replies up to each local stop. Recording them preserves
the relative amplitudes. The [larger calculation](audit.py)
also applies the binary projectors on all 20,020 words at
the first, fifth and last ranges. The complete successful
orientation effects agree with the unmonitored ones.

On this history home $7+j$ is neutral from the count at
which the leading rank leaves it through the count before
the following rank reaches it. Its reply is $a_j-b_j$ in
the [phase formula](PAIR.md#why-the-far-pair-carries-the-response).
Subtracting their sum leaves $T-3$. The reader obtains

    1 3 6 7 8 11 14 15 16.

These agree with the observed gaps from the three-count
reference before the terminal operations. The detector
stops were selected at the earliest simultaneous arrivals.
The inverse receives neither their local dates nor the
contact order. The comparison tests a method of reading
those dates. It assigns no proper duration to a record.

## Resolution and replay

Allow .005 total sampling error for at most 1,024 complex
comparisons using the two-component bound in the phase test.
Allow .005 for 400 binomial acceptance intervals, by
inverting the two tails at $.005/800$ each and widening
each endpoint by $10^{-9}$ for numerical rounding.
The resulting simultaneous sampling coverage is at least
99% on the declared questions. This includes the grouped
preparations, both reference checks and the pooled means.
The calculation assumes the stated apparatus, fixed price
law, absence of unmodelled losses and independent copies.

With the [module prefix](README.md#replay) and the earlier
flight records in place, run both commands.

```sh
python -m "$m.reference"
python -m "$m.turns"
```
