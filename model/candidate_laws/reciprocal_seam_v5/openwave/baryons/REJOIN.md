# Does changing the companion prepare the other line?

**2a · No, even allowing arbitrary relative phase and loss to positive
companions.** After one visit to the companion, the next pair frequency
on P is .062507. The two prepared lines allow at most .045150.
One terminal electric bit per copy suffices for this comparison.

[Rates in billionths](rejoin.json) · [Calculation](rejoin.py) ·
[Checks](test_rejoin.py) · [v5 release](../../SPEC.md#release-and-detection)

## What the holders do

**2b · Shared addresses and ordering.** Use the [ten homes](GUIDE.md)
in the [seven receivers' reconstruction](../world/README.md), Level 202
job `20261216-v5-r13952-02`, shot 0,
[manifest](../../cloud/receipts/level202-r13952/manifest.json) SHA-256
`e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`.
The last three homes in order are 1557806851, 1557806850 and 1557806862.
They compare the rightward electric links $E_7,E_8$ in thirds.
The opening records establish the addresses. All rates here are predictions
for fresh simulated releases.

Prepare the [stationary nine and companion](../row_14/README.md) with
two of each label 1–5, zero exterior, cumulative flux and parked faces.
N has 4 at seat 9, P has 5. Keep the field joint with the material.
All singles give the same primary load tape. Use the
[verified colour sector](../row_13/README.md) and release **all nine**
path links from the start, holding the chord and all outside contacts.
Count the matched continuing comparisons including waits, with left seats
(6,2), (7,1,5), (4,8,0), (3) repeating. Thus seat 9 first meets 8 at
count 3 and returns to it at 7. The coherent inputs, isolation, duration
and clock matching are supplied.

## A prediction from counts 2 and 3

Gauss balance makes $E_8=0,3,-1$ identify companion 4, 5 or positive,
respectively. $E_7=3$ identifies exactly the pair 54 or 45 on seats 8,9.
At count 2 its probability is $a=.069641961$ on N and $b=.083060959$
on P. On separate copies at count 3 let $p,q$ be the probabilities
of 4 and 5. Neither can change until count 7.

Test the hypothesis that at count 6 the parts with 4 and 5 occupy the
corresponding stationary lines at the same list offset. Allow any other
motion with a positive companion. The pair question commutes with the
companion question and rejects the positive sector. Its answer must be
$pa+qb$, even if the two lines interfere in a later experiment. Asking
only $E_8\ne-1$ at 3 gives the ceiling $(p+q)\max(a,b)$.

| Launch | $p$ | $q$ | Prediction | Ceiling | Pair at 6 |
|---|---:|---:|---:|---:|---:|
| N | .574996 | .034800 | .042934 | .050650 | .054480 |
| P | .041505 | .502071 | .044593 | .045150 | .062507 |

Keeping link 8 parked instead restores all four rates at count 6
to their count-2 values, as the stationary interpretation predicts.
The coarse test survives absolute error .002 on each bit rate on N
and .01 on P, including the calibration. Raise both factors of the
ceiling by the error and lower the result by it. These are required
resolutions. No trials were sampled.

At 6 the pair frequencies conditional on the companion going from
4 to 5 on N or 5 to 4 on P are .536453 and .503043 respectively.
Positive companions lie outside those two denominators.
For a binary rate $u$ against the
intended line's $v$, projecting onto each answer and applying
Cauchy–Schwarz bounds the overlap by
$\sqrt{uv}+\sqrt{(1-u)(1-v)}$. Thus at least .251 and .244 of the
respective changed components lie outside their target lines even
allowing .0001 absolute errors on the joint, marginal and reference
rates. These are normalized conditional weights. Every launch enters
the original rates.

## A common transfer and a coherence control

The pair has $E_8=0$ or 3, giving a difference $9/108=1/12$ in
the electric part of the layer generator. Both orders have the same
hop probability $h=[(\pi/4)\sin(w)/w]^2=.499698076$ with
$w^2=(\pi/4)^2+(1/24)^2$. Separate sharp pair releases with incoming
flux 3 and zero right exterior check this number. It predicts the
4 to 5 and 5 to 4 rates $ha,hb$ at 3.

At 6 let $x,y$ be the unconditional probabilities of 54 and 45.
At 7 the 54 rate minus $(1-h)x+hy$ isolates interference. Copying
just the bit $E_8=0$ at 6 on additional copies erases this excess,
retaining both answers. The pair rate stays fixed across the last visit.
On P the ordinary 54 rate .047012 falls to .031247 with the bit.
On the two-line hypothesis $x=pa,y=qb$, so the absolute excess
could be at most $2\sqrt{h(1-h)paqb}=.010979$ by Cauchy–Schwarz.
The observed .015765 still exceeds the ceiling with .001 error per rate
even allowing any $h$ in the bound. On N this interference test alone
is inconclusive. The one-bit comparison above needs no inserted record.

## What this prices

The signed cut change and the return contrast test the same contact.
They exclude identifying the changed charge with the other prepared
line. The [earlier one-visit beat](../../../reciprocal_seam_v4/openwave/row_15/nine_meter.md)
compares coherent prepared inputs and remains a distinct question.
No sequence of these exchanges fixes an energy zero per isolated label.
Assigning $+s$ to each 4 and $-s$ to each 5 per list adds exactly zero
on the ten at every allocation, yet shifts the assigned N minus P
price of the nine by $-2s$. This is an accounting freedom in interpreting
the registered generator. Neither binding, a rest mass order nor an
absolute mass scale follows. An independent comparison fixing the
companion contribution would be needed even for an ideal line swap.

From the repository root use
`python -B -m model.candidate_laws.reciprocal_seam_v5.openwave.baryons.rejoin`.
