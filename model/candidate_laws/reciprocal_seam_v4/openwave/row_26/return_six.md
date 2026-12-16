# Six outside readings at one appointment

**2a · What to ask.** On the [resonant return](free_return.md), suppose
the stocks, the opposite jumps (+4,−4) and both certain return transfers
are independently certified. Keep the registered gain, electric zero,
orientations and appointments. The initial magnetic readings may be
unknown. At field write one, before the releases, ask for six absolute
oriented electric readings. No link touches B, K, D or L.

Add 1597170000 to each address below. Let S be the **sum**, in thirds.

| Sender | Receiver | Sender | Receiver |
|---:|---:|---:|---:|
| 7767 | 7765 | 7737 | 7414 |
| 7743 | 7742 | 7786 | 7789 |
| 7432 | 7764 | 7733 | 7741 |

The [record](free_return.json) gives S = 2, 11, 20 on the three launches.
In the registered units the field work on both contacts together is

    W = (S − 11)/243.

Errors below 3/4 per reading distinguish the three values by rounding
to the nearest allowed sum. For arbitrary incident fields use the
continuous error bound 6ε/243 instead. Knowledge of a three-value
menu can simplify the test. The minimum proved below concerns the
larger class without that prior.

## Why the later records drop out

Use the [face recurrence](hidden_face.md). Let T = e₃+e₈−2e₇ be a
row on face readings. With J=(j,−j), j=4, and E₁ the pre-release
electric readings, z₁−z₂=HC(E₁+J). The [two certain transfers](ReturnWorkSign.lean)
force the second free electric increment on each contact to vanish.
Thus T z₂=0. The three face sizes are one. Consequently

    9W/(χj) = 9T(z₁+z₂) = T C E₁ − 6j.

Subtract the vertex gradient of the potential below from CᵀTᵀ.
Potentials at unlisted holders are zero.

| Holder | A | B | D | E | 7786 | K | L | 7741 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| φ | 1 | 2 | −2 | −1 | −1 | −2 | 2 | 1 |

The [calculation](free_return.py) checks every coefficient. Besides the
six links only −7 on BK and +7 on DL remain. The resonant contact
readings are −j/2 and j/2. Gauss balance therefore gives
T C E₁ = S + 7j + φ·q. The specified charges give φ·q=−15. With
χ=1/108 this proves the formula.

## Why five can fail

Allow arbitrary balanced incident electric fields and arbitrary initial
magnetic entries on the same closed chart. Restrict questions to
individual electric links at the first write. Even an adaptive
deterministic reader cannot always recover W with five replies.

The [six witness faces](test_free_return.py) each have circulation −1
of the coefficient row T C. They avoid both firing links. Take any
completed interrogation and join adjacent faces in the dual graph
only across the queried links. A component with k witnesses and at
least one other face needs at least k queried links. With fewer than
six queries some nonempty component R consists entirely of witnesses.

Add x = Cᵀ1_R to E₁. This changes no answer, no charge and neither
contact reading. The same interrogation follows. Realize the change
by adding HCx to z₁, x−CᵀHCx to E₀ and HCx+HC(x−CᵀHCx) to z₀.
The free equations give exactly these differences and leave z₂ fixed.
Both resonances survive. But 9W/(χj) changes by −|R|. One can multiply
the whole perturbation by a common denominator if integral launch
readings are required. The tests replay each witness separately with
a factor of nine and obtain a work shift of −1/27 in every case.
They also verify that a factor of 324 makes every initial electric
and integrated magnetic change integral.

This establishes the minimum for that instrument and those preparations.
It excludes the cost of certifying the resonances and the charges. A
known magnetic start, measurements on several dates or direct access to
face readings are different instruments. The experiment measures field
work. A separate theorem would have to relate this quantity to gravity.
