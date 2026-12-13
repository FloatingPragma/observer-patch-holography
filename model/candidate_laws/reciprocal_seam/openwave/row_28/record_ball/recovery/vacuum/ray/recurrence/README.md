# Can the pulse tell the receivers when to look?

[Newly received load tags](commits/README.md) select both appointments on the committed record clocks in a joint replay. The tags do not carry the electric outcomes.

**The sender and each receiver can date a single local field reading
without a clock label.** At the two arrivals, the field gives ages 2
and 3. Comparing the receivers' hands with one charged exposure gives
2 and 3 independently of the numerical action unit. Each counter
would notice an extra application to its hand. The comparison
calibrates the two operations against each other at these appointments.

[Question](DESIGN.md) · [Decoded ages and nearest alternatives](record.json)
· [Replay](read.py) · [Independent checks](test_recurrence.py)
· [Charged comparison and hands](../transfer/README.md)

## What the pulse dates

Keep [formation 30004791520251](https://ldc.floatingpragma.ai/catalogue.html?run=level202-r3000&id=30004791520251)
on the 27-face aperture of release **20261203-electric-seams-v1**,
run **level202-r3000**, manifest SHA-256
**4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47**.
Start with zero magnetic reading, sharp electric transfers, closed
exterior and no further field drive. The archive contains both signs
of Near and Far through 3,000 free advances on shot zero. The sender's
comparison, alternative openings, bridge hands and terminal tests are
replays. The appointments were selected from that shot.

Use a magnitude in charge thirds from one contact. Ignore the signal
sign, the appointment number, the hand and the identities of the
opening transfers. Admit all 64 sharp openings and every age from
zero through 3,000. These are ages of this released signal. The sender
1597173417 reads its other contact toward 1597173419. The pulse
itself supplies the changing readings with no booked clock drive.

| Listener | Seam | Magnitude | Only age | Compatible openings | Sufficient absolute accuracy | Closest other age |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Sender | 70 | 13/9 | 2 | 16 | 0.0002 | 2,013 |
| Sender | 70 | 137/81 | 3 | 16 | 0.0005 | 1,191 |
| Near 1597173411 | 51 | 1/27 | 2 | 32 | 0.0000005 | 39 |
| Far 1597173328 | 1 | 1/243 | 3 | 16 | 0.00000025 | 1,799 |

All compatible openings have the transfer on 71. Far also excludes
the interfering opening on 163. A quiet reading admits many ages.
At accuracy 0.000001, the measurement intervals overlap another age
at **both** receivers.

The replay uses the [free recurrence](../../../../../../../particles/observer_census/free_modes/README.md)
on six basis transfers. With seam by face incidence C let
$q_t=9^t B_t/3$ and $e_t=9^t E_t$. The registered step gives

$$
q_0=0,\quad q_1=-C^TE_0,\quad
q_{t+1}=(18I-C^TC)q_t-81q_{t-1},\qquad e_t=9e_{t-1}+Cq_t.
$$

For every entry in the table the smallest nonzero difference on
these 192,064 alternatives exceeds twice the displayed error.
The tests step the two fields separately at the closest alternative.
With the declared charged factor, the unsigned weak rate
$\sin^2(F/27)/3$ also dates the arrivals. For $0≤F<4$ its derivative
is at least $F/2187$. All magnitudes here are below 1.784. Sufficient
rate accuracies are $8×10^{-12}$ at Near and $4×10^{-13}$ at Far.
These demanding accuracies concern using the weak rate alone.

## Compare the hand with one exposure

For an independent calibration use both the sharp magnitude $F$ and
the weak frequency $r$ on matched copies. Leave the action unit out
of the decoder. In the [terminal comparison](../transfer/README.md)
the alternatives $F±2$ have electric phase difference
$8F h/(2κ)$ in one application. Write $α=h/(4κ)$. A bridge hand
accumulates $β$ in the same convention. Including all five input
labels, the two observed probabilities are

$$
r=\sin^2(8Fα)/3,\qquad
P=(3\sin^2(16β)+\sin^2(9β))/5.
$$

Take the first increasing branch for the terminal assay and
$0≤β≤1/16$ for the hand. Both readings are strictly increasing on
the stated intervals. Comparing $β/α$ measures the number of equal
applications on the hand. This uses the same c4 factor on electric
links with and without faces. It requires a common release and a
matched hand preparation, with the counter closed before the terminal
assay.

Use the field accuracies above and absolute errors $10^{-10}$ in
$r$ and $10^{-5}$ in $P$. The replay bounds $α$ between 0.0045 and
0.00475 at either receiver using $x-x^3/6≤\sin x≤x$. Inverting the
hand gives the following bounds, rounded outwards.

| Reader | Hand probability | Applications from phase | Only integer | Field age |
| --- | ---: | ---: | ---: | ---: |
| Near | 0.01445834 | 1.9486 to 2.0584 | 2 | 2 |
| Far | 0.03225386 | 2.9235 to 3.0870 | 3 | 3 |

The Far to Near accumulated phase ratio lies between 1.4992 and
1.5008. Removing or adding one hand application alone breaks each
match. Exact rates give $α=1/216$ and ratio $3/2$. The declared
$h=1/3$ then gives $κ=18$ in these units. This recovers the setting
from calculated instrument frequencies. No independent experimental
value for the action quantum was measured.

There is a separate long wait check. With $α=1/216$ fixed, the
hand probabilities alone also separate each target from every other
integer count through 3,000. The closest are 1,737 and 1,953.
The shorter comparison's 0.001 tolerance permits these alternatives.
The replay evaluates the two cosines after dividing their arguments
by 512. On arguments of magnitude at most one the degree 24 Taylor
remainder is below $1/25!$. Rounding down at scale $10^{32}$ adds
less than $10^{-28}$ before doubling. Nine double angles amplify
these errors by less than $5^9$ plus nine propagated rounding terms.
The final rates are within two units at scale $10^{14}$.

## What a proper time would add

This provides a finite check of the [c3 schedule](../../../../../../../SPEC.md#declared-construction)
between free advances and hand applications. No appointment labels
enter either decoder. The two instruments agree at these events.
The archive contains no independent c6 journal commits with these
hand results. An observer could store fewer records while the pulse
and unobserved hand continue. No offset between remote clocks is
recovered without their starting conditions.

For the [affine proper-time implication](../../../../../../../../../../Lean/Time/ProperTimeCalibration.lean)
one must also identify these events and a unit timelike displacement
per elapsed interval. Assigning a common factor $s$ to durations and
$1/s$ to all proper frequencies and energy gaps preserves every
comparison here, including work times duration in action units.
The measured correspondence supplies no absolute duration, stationary
lapse or horizon area. The field age alone gives no distance.

From RER, run the following. Omit the mounted argument for the
deposited prefix and full recurrence.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_28.record_ball.recovery.vacuum.ray.recurrence
d=$(printf %s "$m" | tr . /)
root='/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations'
python3 -B -m "$m.read" --mounted "$root" | cmp - "$d/record.json"
python3 -B -W error -m pytest -q -o consider_namespace_packages=true -p no:cacheprovider "$d"
~~~
