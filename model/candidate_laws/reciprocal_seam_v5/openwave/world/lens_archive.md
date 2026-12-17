# Which openings lie within both contact ranges?

**2b · Membership.** The ten homes in the [boundary test](LENS.md)
are exactly the intersection of two *full* closed contact balls.
This follows from archived local enrollment, allowing every exterior
shortcut. The boundary tested there is relative to observer 0's ball.

[Four-ball extract](lens_archive.json) · [Reconstruction](lens_archive.py)
· [Checks](test_lens_archive.py) · [Survey](../echo/README.md)

Add 1,597,150,000 to home names. From each centre, expand one contact at
a time. Ask each newly reached home strictly inside the radius for all
three gateways, following every enrolled one. Every path of length at
most the radius must extend a shorter such path. This proves completeness
by induction. The [first-receipt theorem](RULER.md) gives the same
distances for initial load delivery. Only observer 0 among these four
centres is one of the seven joined receivers. For the others we infer
membership from mutual contacts, without claiming archived sender clocks.

| Centre | Contact radius | All homes | Also in observer 0's ball |
|---|---:|---:|---:|
| 1118 (observer 0) | 3 | 15 | 15 |
| 1115 | 3 | 16 | 10 |
| 1112 | 4 | 23 | 10 |
| 1114 | 4 | 26 | 10 |

The first row recovers exactly the isolated survey panel. Each of the
other three gives the same intersection with it, namely 790, 796, 1106,
1112, 1113, 1114, 1115, 1117, 1118 and 1119. All in-range distances
to panel members agree with the separate isolated echo survey. Equal
membership does not select a unique centre or radius. The three
crossings **within the panel** are 5, 6, 9. The ten-home region also has
enrolled contacts 1114–1161, 1112–788 and 796–799 beyond the panel.
Those reports do not enter this boundary count. No proper length, area
or volume is assumed.

## 2a · Does the same prediction survive the complete primary list?

Yes for this comparison. Start with the guard at 4, the crossings and
the incoming question at 10. At both ends include every earlier
appointment and repeat. This closes exactly on panel contacts
0, 3, 4, 5, 6, 8, 9 and 10. Their service ranks are
3, 6, 7, 8, 9, 15, 16 and 19. The closure uses each participant's order.
The ranks do not measure time. Later interventions cannot alter retained
incoming reports. This argument does not certify every panel outcome.

Repeat the [v5 primary](../../SPEC.md#primary) on fresh sharp copies
with the actual initial labels at these nine homes and zero initial
fields. No vacancies enter this closure. A single beside a double costs
one fair bit and equal loads keep both stocks. The guard at 790 passes
with probability 1/4. Conditional on passing, observer 0 at its third
service meets 1119 at that home's first. The boundary count uses both
incoming ends on 5, 6 and 9.

| Boundary | Incoming 1118,1119 | Outward change at 1118 | Conditional probability |
|---:|:---:|---:|---:|
| 3 | 2,1 | 0 | 3/8 |
| 3 | 2,1 | +4 | 3/8 |
| 2 | 1,1 | 0 | 1/4 |

Shot zero has the first result. The frequencies are exact predictions,
not sampled repetitions. The two-single indicator has variance 3/16.
The last row leaves labels 5,2 with zero internal link. Extending to
the last primary visits of both homes adds only 1117–1119, rank 20.
Half the last row loses its second single, leaving **1/8** of guarded
starts with two singles. On separately supplied isolated releases,
substituting the panel colour 1 for 2 preserves the charge and the
one-visit transfer probability 0.4990462653. The fresh stopped release
and active detector are outside the primary archive.

## Can the crossings replace the guard?

**For frequencies under the registered preparation, yes.** Keep the
three-contact count $B$ above. Let $X$ be the incoming single bit at
785 on contact 6. Read a further bit $Z$ at 796 on entry to 796–799,
service rank 35. This is its next contact after 11 and one of the
three extra crossings. Use the same trial. No report of 790 or 1113
is needed to form the scores. With $G$ the hidden guard bit and $I$
the two-single bit at 10, the native means obey

$$
 \mathbb E[Z\mid X,B,G,I]=X/4+G/2,
 \qquad \widehat G=2Z-X/2,
 \qquad
 \Pr(I=1\mid G=1)
 =\frac{\mathbb E[\widehat G\,1_{B=2}]}{\mathbb E[\widehat G]}
 =\frac{1/16}{1/4}.
$$

After 6, home 796 holds a single with probability $X/2$. At 11 it
meets 790 whose load is single exactly for $G=1$. Equal loads stay
and mixed loads average by a fair placement. Neither $B$ nor $I$
selects those two coins once $X,G$ are fixed. This proves the
conditional identity and permits any reweighting that preserves it.
The score can be negative. It is not a trial decision. If both means
are known to absolute error $e<1/4$ at reference, their ratio errs
by at most $5e/[4(1/4-e)]$. On the native pool alone there is an even
shorter check. $B=2$ forces 1118 to have entered 8 double. The guard
then occurs on half these trials, so twice the unguarded frequency
of $B=2$ gives 1/4.

**For arbitrary reweighting, no.** The [test](test_lens_archive.py)
fixes four actual alternatives. Require 1118 double on entry to 8,
785 double on entry to 6 and zero changes in the tested predecessor
list through 11 except at 4. For each $B=2,3$ the alternatives $G=1,0$
have masses 4/256 and 8/256. Both give identical crossings at fixed $B$.
Only 790 and 1113 differ in outgoing stock after this list. Both have
finished their primary contacts. Couple all remaining choices identically,
so the other three crossings agree too. Move probability $t$ from
$G=0$ to $G=1$ at $B=2$ and reverse the move at $B=3$ (take
$|t|<4/256$). Every primary crossing record and the overall guard
frequency stay fixed, but the guarded single-pair frequency increases
by $4t$. This controls the selected mixtures. It does not alter the
law or address extra interior or booked measurements.

## Audit trail

Level 202 job 20261216-v5-r13952-02, seed 2026120202, shot zero,
[manifest](../../cloud/receipts/level202-r13952/manifest.json) SHA-256
`e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`.
The extract includes material indices, three neighbour offsets, the
first 14 row bytes, starting label, three signed fields, and indices
and bytes in the [official seven-way join](../../research/holography/receivers/stream.py).
The JSON SHA-256 is
`3a9e3ea28adbb6106f6dcfe97fc8b82ec96a59e75db1bf72498cdff6cf8a9f4c`.
Optional mounted `extract()` verifies the manifest and reads 37 indexed
homes, without rehashing the full arrays.

The [Collider reader](verify_ldc.mjs) also verified all 1,036 chart
inversions and 7,252 counts at these homes using the [World
registration](README.md). Nine appear in its display sample.
Local reader SHA-256
`e07d43a9a166736b5a6e81063b9bbf0a3f65643fbb0034357319b4185da3e7b5`.
The optional last command requires the sibling Collider checkout.

~~~sh
d=model/candidate_laws/reciprocal_seam_v5/openwave/world
p=model.candidate_laws.reciprocal_seam_v5.openwave.world.lens_archive
python -B -m "$p"
python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true "$d/test_lens_archive.py"
python -B -m "$p" --ldc | node "$d/verify_ldc.mjs"
~~~
