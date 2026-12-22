# Can separate settlements set the scale of a step?

**2a · Calibrating Unison Arc.** On levels 3 and 4 two readings agree
with one third in the declared instrument units. Both reject half and
twice that step. The calibration includes uncertainty in the contact
response. Arc is the reference law. The final law has not been found.

[Reader](standards.py) · [Results and commitments](standards.json) ·
[Tests](test_standards.py) · [Instrument equations](UNITS.md)

At each level $L$ from 0 to 4, home 0 compares the delivered active
records with home 19, 79, 319, 1279 or 5119 respectively. Each pair
uses four different seeds. Use pulse $1801+L$ to choose projections
and pulse $2801+L$ to measure the response. Take their common prefix
length, respectively 2, 3, 65, 98 and 638 writes. Reserve the complete
quiet settlements $3801+L$ and $41001+L$ for the two scale readings.
No difference between launches enters either test.

Assume a common contact response on each level, the
[Arc instrument equations](UNITS.md), independent Gaussian meter
streams across seeds, and allocation and stopping determined by
variables independent of the meter errors used below. In particular
the signs of the opening contrasts can affect allocation. Their
magnitudes and the errors of the opening means are independent of
those signs. The signed transfer unit and recoil convention are
supplied. No response coefficient transfers between levels.

## Estimating the response with noisy rates

Write $C=hG$ for the side response to rate and $a=hm$ for the pin
response. Group the two directions of each side by
[contact labels](IMPULSE.md). Within each unordered pair of labels
select disjoint sides greedily by address and orient their endpoints
in the same label order. For each write form a row of $X$ from the
two rates $(Y_i,-Y_j)$, summing the columns for equal labels. Let $y$
be closing side reading minus opening mean in that orientation. For
the pin use all corners, the single rate column and the closing minus
opening pin reading.

At the true coefficients $c$, the drift residual $e=y-Xc$ cancels
the incoming motion, including the launch. Within this group, disjoint
endpoints and fresh meter errors give independent normal entries of
common variance

$$
 2/s+\tfrac12\|C_{i,:}\|^2(1/s+s/h^2).
$$

Use the full side row even for equal labels, and replace the squared
norm by $a^2$ for the pin. The measured rates share noise with $e$.
Instead of conditioning on $X$, orthonormalize the corresponding rate
columns from the first settlement to obtain $U$. Conditional on this
independent pilot and the allocation histories, spherical symmetry
in $N$ rows gives

$$
 \|U^T e\|^2/\|e\|^2 \sim \mathrm{Beta}(d/2,(N-d)/2),
 \qquad d=\mathrm{rank}(U).
$$

Use the upper quantile $k$ with tail probability $\alpha$ divided by
the number of groups including the pin. Put $M=UU^T-kI$ and
$Q=X^TMX$. Completing the square in $e^TMe\le0$ gives centre
$\hat c=Q^{-1}X^TMy$ and coordinate radii
$\sqrt{-(y-X\hat c)^TM(y-X\hat c)(Q^{-1})_{ii}}$.
Stop on deficient pilot rank, nonpositive $Q$, empty set or an
unresolved sign. A union bound covers all groups even when they
share reports. Write $E,\epsilon$ for the resulting side and pin
radii. The [operator check](test_standards.py) compares with the
installed level 3 map after calibration.

## Carrying the errors into both scales

Use the same [blocks of three](UNITS.md) on the quiet records.
For the first two writes use nonadjacent stars. At the fitted centre
form $D,f$ as in the transfer measurement. Take $d,b$ to be the
norms of the entrywise bounds $E^T|Z|+\epsilon|U_{\rm pin}|$ and
$E^T|F|$ stacked over those stars and writes. Define

$$
 q_0=f^TD/(f^Tf),\quad S=\|D-q_0 f\|,\quad
 B=d+|q_0|b,\quad l=\|f\|-b.
$$

Require $l>0$. For any admissible coefficients, the changed residual
at $q_0$ has norm at most $S+B$. Its projection on the changed
predictor, divided by the squared predictor norm, changes the slope
by at most $B/l+bS/l^2$. The second term uses the orthogonality of
the original residual to $f$. Add the
[Student radius](UNITS.md#how-a-transfer-changes-a-rate) bounded by

$$
 t_{N-2,1-\alpha/2}\sqrt{\rho/(N-2)}(S+B)/l,
$$

where $\rho$ bounds the largest selected $\|C_{:,i}\|^2+a^2$ divided
by the smallest throughout the box. On level 4 calibration contributes
less than 0.047 and sampling less than 0.231 to the radius.

For the third writes take disjoint sides. For each side let $x_i$
collect the measured drift residuals at the fitted centre and let
$d_i$ be the norm of the corresponding entries of $E|Y|$. Bracket
the true residual norm by $\max(0,\|x_i\|-d_i)$ and $\|x_i\|+d_i$.
The [fluctuation statistic](UNITS.md#how-far-a-detector-fluctuates-during-drift)
increases with each squared norm and decreases with each squared side
coefficient. Use the lower norms with the largest coefficients for
the lower limit and the opposite extremes for the upper limit.
Include the uncertainty in precision $s$ from the opening contrasts.

## What the two observers can distinguish

Take $\alpha=0.05/20$ for each of calibration, transfer, precision
and fluctuation at each level. The union bound gives at least 95%
simultaneous coverage for this fixed procedure under the stated
assumptions. The procedure was developed on public records. The
bound omits analysis selection and floating point error. The intervals
below round outwards. Both $q$ and $r$ read the inverse step.

| Level | Transfer $q$ | Fluctuation $r$ |
| ---: | ---: | ---: |
| 0 | −10.125–18.094 | 0–20.305 |
| 1 | 0.206–7.040 | 0–10.567 |
| 2 | 1.959–4.265 | 0–4.403 |
| 3 | 2.425–3.549 | 2.069–3.479 |
| 4 | 2.731–3.286 | 2.841–3.176 |

**2b · Clock interpretation.** Inverting at level 4 gives
0.304–0.367 by transfers and 0.314–0.352 by fluctuations. A change
in transfer gain alone leaves the second test intact. A common
change of both standards can still preserve both records. Neither
reading compares elapsed time along two independently travelled
paths. That proper time test remains open.

## Replay

Use the [pulse and quiet archives](FLIGHT.md#replay) and run from
the repository root.

~~~sh
p=model.candidate_laws.unison.round_screen.spectra.identification
python -B -m "$p.standards" ROOT standards.json
~~~
