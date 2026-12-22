# Two clocks that the entire hand record cannot separate

**2a · 2b.** On one fully settled Thread history, all the hand signs
together leave a one-tick ambiguity. There is a positive, variable
rate at seam 328 which removes the discrepancy in the
[four-station travel table](TETRA.md#what-the-clocks-permit) and
gives **exactly the same conditional probabilities for every hand
reading on the ordinary history** as the usual free turn. The
solution was constructed retrospectively from the measured pulses.
Its large excursions make it a useful test of identification.

[Exact witness](retime.py) · [Rational centre and bounds](retime.json)
· [Independent test](test_retime.py) · [Other clocks](RATE.md)
· [New preparations at the same station](STATION.md)

## Which comparison is ambiguous?

On ordinary L3-1663001 the [two deliveries](rate.json) to 0 and
1279 agree through active label 443. Their seals are at 491 and
487. The assigned modular reference advances $\pi/(6\log 3)$
per write. This reference, the record labels and the actual law
stay fixed. Compare two **interpretations of elapsed time** in
units of one reference increment. To make them testable we impose
an extra condition. A factor $b$ in elapsed time multiplies the
free hand turn at that home. It changes neither the recorded port
pulses nor the link operation, contact decisions or hand read rule.

In one description $b=1$ everywhere. In another multiply the turns
at both homes of station B, 1033 and 1038, by $1+x_t$ at local
labels 131 through 161 only. All other increments are one. Require

$$
\sum_{t=131}^{161} x_t=-1,\qquad 0.367 < 1+x_t < 1.633.
$$

In the travel table all early arrivals at B have labels at most
17. The late arrival is at 188. These assignments preserve the
early times and put the late arrival at 187. By substitution the
twelve directed durations are reciprocal, 13 for A–B and 14
otherwise. The ordinary clock leaves the one early arrival
unexplained by exact reciprocal travel. Either interpretation
can keep the measured changes in appointment order.

The travel table combines **different** preparations. The sign
identity below covers the ordinary one only. The witness has
no claim to predictive validity for the three early launches.
It exceeds the separate one-percent calibration proposed in the
[geometric control](TETRA.md). A rate bound needs independent
evidence. The much gentler constant slowdown over 171 turns has
a [different sensitivity bound](RATE.md).

## 1 · Where an entire interval survives

After its recorded read on 124 at 1033 and 130 at 1038 each hand
starts in the registered preparation. Both remain at home, with
no further read through 160. Take the comparison immediately
after the free turn of 161 and **before** its first contact.
The hand at 1038 moves later on 161. A comparison after the swap
would need to follow it.

The only settings used between the resets and this comparison
are the ordered addresses and the [recorded incident opening
pairs](rate_openings.npz), delivered to both receivers. The
lower endpoint uses $(l-h)/\sqrt{12}$ and the upper uses its
negative. The [calibration](../../unison_loom/law.py) fixes the
corresponding port rotation. In particular the calculation needs
no reconstruction of a late link from earlier interactions.

## 2a · A finite certificate

The [hand](../../unison_spindle/law.py) has block dimensions three
and two. Write $R=(3+\sqrt5)/2$, $\theta=\pi/6$ and $n$ for the
unit vector at port 1. The free generator is $I-nn^*$ on the
triplet and $R I$ on the doublet. Every port pulse preserves the
blocks. Remove the common doublet free phase from both. Then the
only dependence on the proposed rate is the triplet matrix

$$
 U(b)=\exp(i\theta b [(R-1)I+nn^*]).
$$

Start a unit triplet in its first coordinate. For each home apply
the actual pulse sequence with the trial free turns, and undo the
corresponding ordinary triplet sequence at the end. The resulting
unit vector $v$ must equal $(1,0,0)$. Five real equations suffice
near this vector. Use the three imaginary coordinates and the
last two real coordinates. Include the sum equation above. This
defines $F:\mathbb R^{31}\to\mathbb R^{11}$. At a zero with
positive first real coordinate the **whole** five-component
detector agrees up to a common phase. A swap transports the
entire hand. Every later operation before the next read is common
to both descriptions. A sharp read ignores the common phase and
resets to the same preparation for either sign. The hand outcomes
never choose future contacts. Thus the joint distribution of all
active and private hand outcomes agrees conditional on the common
non-hand settings. No conditioning on a hash containing the signs
is used.

### From a numerical fit to an exact solution

A numerical search varied the 31 rates to match the two responses
and total, then reduced the largest absolute rate change. The
search proves no optimum. The certificate needs only the stored
rational centre $x_0$ and the actual readings. It treats each
delivered binary opening number as exact, with ideal unitary
calibration. In 512-bit ball arithmetic the [checker](retime.py)
propagates all first derivatives by inserting the generator at
each variable turn. It encloses

* $\|F(x_0)\|_1 < 10^{-12}$ and both first real coordinates above 0.99,
* $J=DF(x_0)$ with an invertible $JJ^T$,
* $A=J^T(JJ^T)^{-1}$ with the sum of all absolute entries below 122.

In particular $JA=I$ and $\|A z\|_1\le 1000\|z\|_\infty$.
Every second partial of a component of $F$ has magnitude at most
4. Two insertions cost at most $(\theta R)^2<4$ by unitarity.
The sum row is linear. On $\|z\|_\infty\le 10^{-10}$ the map

$$
 z\longmapsto z-F(x_0+Az)
$$

has derivative norm at most $4\cdot1000^2\cdot10^{-10}<0.001$.
Its displacement at zero is below $10^{-12}$, so it maps the
closed ball inside itself. The contraction theorem gives an
**exact** root within $10^{-7}$ in one-norm of the rational centre.
The rate bounds hold throughout, and the possible change of the
first real coordinate is at most $2\cdot10^{-7}$. This also keeps
$DF(x)A$ invertible at the root. By the implicit function theorem
there is locally a 20-dimensional family of such solutions for
this preparation. This concerns ideal detector probabilities.
It makes no claim that floating point trajectories coincide bitwise.

The [second calculation](test_retime.py) uses the full five-component
matrices. At the stored centre each residual after removing a common
phase is below $10^{-13}$. Simply spreading the lost tick evenly
over these 31 writes instead gives overlaps of about 0.878 and
0.874. That control checks sensitivity of the calculation. An
overlap alone is no measured sign difference.

## What an independent comparison changes

[Transfer plan](RETIME_PLAN.md) · [Three previous L3 settlements](../last_clock/README.md)
· [Measured suffixes](terminal_pulses.npz) · [Results](retime_transfer.json)
· [Independent checks](test_retime_transfer.py)

Apply the fixed profile to a hand whose last reset precedes 131
and whose active history includes 161. Score the sign at the
owner's seal using its remaining ordered pulses and ordinary
delivery turns. The signs are private. The table combines the
owners' files in the laboratory. **Neither B address qualifies.**
On 1573001 and 1573003 both reset later. On 1573002 active repair
ends at 75. The [direct test at B](STATION.md) supplies a new
preparation for precisely that reason.

The separate control copies the profile to **every eligible home**.
The table gives natural log likelihood ratios in favour of the
usual rate, conditional on the calibrated pulses and independent
sign draws. Expected counts use each owner's own settings.

| Start | Eligible | Plus | Expected ordinary | Expected changed | Log ratio |
|---|---:|---:|---:|---:|---:|
| 1573001 | 230 | 49 | 46.54 | 49.25 | 27.43 |
| 1573002 | 0 | — | — | — | — |
| 1573003 | 71 | 13 | 14.33 | 13.61 | −2.98 |
| Pooled | 301 | 62 | 60.86 | 62.86 | 24.44 |

One sphere favours the changed rate. The pooled log ratio remains
above 24.44 with $3\times10^{-7}$ per probability for the root
neighbourhood and $10^{-8}$ numerical slack. Indeed the absolute
derivative of any binary probability in one turn is at most
$2\theta R<3$. Counts alone barely differ. Which owners gave the
plus signs matters. The control distinguishes this **fixed** copied
profile. A different profile chosen after each new record is a
different hypothesis.

## Replay

Use the [Thread environment](../REPLAY.md) and
[the two-receiver extraction](RATE.md). From the repository root,

~~~sh
p=model.candidate_laws.unison_thread.signal_clock
d=model/candidate_laws/unison_thread/signal_clock
python -m "$p.retime" | cmp - "$d/retime.json"
python -m "$p.retime_transfer" | cmp - "$d/retime_transfer.json"
python -m pytest -q "$d/test_retime.py" "$d/test_retime_transfer.py"
~~~

For a fresh extraction from the three full [Compass runs](../last_clock/README.md),
use a new file, preserving the originals. This checks every owner's
delivery and private seal. The compact replay checks the retained
pulse series against the earlier forecasts and signed records.

~~~sh
w=$(mktemp -d)
python -m "$p.retime_transfer" ../runs/thread-compass-157 "$w/pulses.npz"
cmp "$d/terminal_pulses.npz" "$w/pulses.npz"
~~~
