# What can two receivers learn after a strict pair moves?

All 239 strict contacts in the four small v5 productions
have a recoverable sign **on an unmarked replica with the
same placements**. The production samples themselves give
sharp outcomes. They cannot establish this sign. In 212
cases the two receivers can compare the sign through the
tree release on the travelled links. The other 27 require
additional operations.

[Protocol](TRAIL_PLAN.md) · [Reconstruction](trails.py) ·
[Terminal readings](terminal.py) · [Additional offers](shorten.py) ·
[Custody rule](../../../SPEC.md#appointment-and-custody)

## Which records are available?

Use the [preparation pins](../README.md#what-was-observed-in-the-simulations)
for Levels 1 to 4, with the original whole-sphere loads.
Use `20261216-recorded-seam-v5`, seed 2026120113,
shot zero, campaign `20261216-v5-r13952-02`, SHA-256
`444802462d61062fa3ce4969997db5b008208a4d37e0c8d08a8825509cea250b`.
For each of the 6,800 owners the replay uses the enrolled
ports in ballot order. The three arrays of home, visit
and electric readings match the [production digests](../../../cloud/RESULTS.md#run-manifests)
byte for byte after regeneration. Addresses below are
local to each sphere. The first pair in each row is an
example. The reconstruction retains every contact.

| Level | Birth | Final ends | Production manifest SHA-256 |
| --- | --- | --- | --- |
| 1 | 25, 66 | 25, 66 | `464bb991a20658c92f919cbe7994b8a3a74c897bb52b8b8f4645b283bd26accc` |
| 2 | 285, 277 | 122, 285 | `99e86256181f142248650516a51807caf5f6bbc4341a97c15328f0b4a718d807` |
| 3 | 415, 414 | 409, 415 | `27d2885e379fd3a3a09e00d6f90ce41de0528bd15fa675a27fdffa66bdc31c4e` |
| 4 | 1475, 1472 | 1296, 1475 | `74d873e58f2edb1e7c263de43d7ddc32ce76d0c77cc1700c37ca51548cc8cacf` |

## What preserves the sign?

Fix the initial sharp word, blank fields, public load
reports and private placement and collar bits. Leave
the two labels at each strict contact unread. By the
[primary rule](../../../SPEC.md#primary) the two outputs
are 4,5 and 5,4 with opposite amplitudes. Both have
the same two loads. Subsequent contacts between singles
leave the labels in place. At an odd exchange exactly
one single changes hands. Its counterpart is 0 or 6.
No later strict contact can consume a single.

Follow each member from birth to its last holder.
Join the two routes by the birth link. The resulting
trail has length L equal to one plus the number of
moves of either member. It bounds their final graph
distance from above. Each visited link is fresh.
Distinct pairs have disjoint trail links and distinct
final holders even if they used the same home at
different stages.

Flip just one birth orientation. This changes exactly
the two final labels and every electric reading on
the trail. On each of those links the two absolute
values are 0 and 3, since the competing single charges
are 0 and −3 and the other stock carries one of these
same charges. All load and private records agree.
The relative sign is still minus. Thus each strict
choice gives a separate two-term factor conditional
on the common tape. A sharp copy of either final
label or any one differing field distinguishes the
alternatives perfectly. Tracing that copy out removes
the cross term. A joint evolution before detection
can instead transfer the cross term to one receiver.

The [replay](trails.py) changes one orientation at a
time on the complete tape and verifies the sign, the
two final holders and the entire changed field support.
For n nonzero readings in the sampled orientation the
two electric works on this trail are n/2 and (L−n)/2.
Their mean is L/4 and their standard deviation is
|2n−L|/4. The variances add at fixed tape. The table
compares one sharp sample to that conditional law for
the sum over these links alone.

| Level | Trails of length 1 / 2 / 3 | Equal work in both arms | Sharp work | Mean | Standard deviation |
| --- | --- | ---: | ---: | ---: | ---: |
| 1 | 2 / 0 / 0 | 0 | 0 | .50 | .35355 |
| 2 | 5 / 4 / 1 | 2 | 4 | 4 | .93541 |
| 3 | 38 / 6 / 0 | 2 | 12 | 12.50 | 1.83712 |
| 4 | 134 / 44 / 5 | 25 | 57.50 | 59.25 | 3.86491 |

## What can a detector see?

Use an unmarked copy conditioned on the recorded tape
and on the other orientations as sampled. Enrol only
the selected trail for release, with its actual fields
and spectator labels. In this sample all trails are
paths. Compare to a second copy with one differing link
marked. The exterior agrees between the two alternatives.
If a and b are the two evolved amplitudes projected
onto a lower report at one end, the marked probability
is (‖a‖²+‖b‖²)/2. Subtract Re⟨a,b⟩ for the unmarked
probability. At each end the [detector](terminal.py)
checks the largest observed contrast against explicit
release with common and separate tapes.

Each end counts its first eight incident comparisons.
On a single blank birth link the first probability
on the high-field arm is 1/2+g(sin w/w)²/24, where
g = π/4 and w² = g²+1/24². This follows by removing
the common phase from the two-dimensional generator
with off-diagonal −g and diagonal ±1/24. It gives
.5265098063 against .5 after marking.

| Level | Direct tests | Blocked by double | Smallest best absolute frequency difference |
| --- | ---: | ---: | ---: |
| 1 | 2 | 0 | .05290 |
| 2 | 7 | 3 | .05290 |
| 3 | 41 | 3 | .05290 |
| 4 | 162 | 21 | .05290 |

Of the 60 moved pairs, 33 admit this comparison directly.
On Level 4, receiver 1296 reports .665236 against .374999
at its first comparison. On Level 2, receiver 285 reports
.180729 against .342201 at its fourth. These are selected
illustrations. The simultaneous intervals include the
search over receivers and stops.

For the other 27 pairs the free release would encounter
a residual double. An **additional** test gives each
such double one fresh odd offer with an adjacent end,
choosing the smaller address if necessary. The selected
edges are disjoint here. Keep every refusal. On success
the double moves outside the shortened path. Check that
the omitted field and private tape agree for both
orientations and the retained amplitudes remain opposite.
The exterior and the two words then admit the shorter
release. This intervention does not grant a displaced
member the original stationary reference.

In 24 cases one exchange suffices with probability 1/2.
Three Level 4 cases require two with probability 1/4.
Count a refusal, a successful lower report and a successful
other report as separate outcomes. All 27 comparisons
separate the joint success and lower frequencies by more
than .01322 at some tested end and stop. Summing the
mean extra electric change over one attempt per blocked
preparation, including refusals, gives 0, −.125, −.125
and −1.75 on the four levels. The extra offer apparatus
is supplied. These are changes to the electric term only.

Use [the common frequency radius](../README.md#what-was-observed-in-the-simulations)
below .00001249 for each of the 6,784 direct and 2,592
extra rates. Each setting simulates 2^36 trials. The
combined sampling risk is at most .000009376. The seed
components are 2026120113, level, stream 58 or 59,
zero-based enrolled birth index and receiver address.
The trials are conditional on the specified preparations.
They give no production rate for preparing those copies.

## Can the field comparison be undone?

As a separate apparatus, reverse the later moves with
full field-carrying swaps in reverse order. In each of
the 239 tests a dressed swap on the original birth link
now interchanges the recovered alternatives. Replaying
the moves without an intervening measurement restores
the words and fields and cancels each electric change.
This checks the two inputs separately. The spectators
can have changed since birth.

With the other orientations fixed as above, sum the
mean reversal costs over separate tests of each pair.
In level order these sums are 0, −1.5, −13/9 and −94/9.
The largest positive cumulative cost during any single
reversal is respectively 0, 0, 1/18 and 8/9. They omit
the cost of switching this extra apparatus.

## What does the Level 202 summary imply?

Use [the Level 202 cut](../../../cloud/RESULTS.md#run-manifests),
seed 2026120202, shot zero, observer 0 at 1597151118,
manifest SHA-256
`e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`.
The core has 11,779,822 internal strict contacts, of
which 9,239,810 retain both members. The 8,355,278
complete held groups use a different counting unit.

Across **all owners including the halo** there are
11,942,758 births and 72,525,353 odd exchanges. The
core reports 2,707,286 moved formed singles and 60,795,060
moved original singles. Each requires at least one
distinct exchange. Add the former count to the number
of births for a lower bound on total trail length.
For an upper bound add all exchanges except the minimum
required by the originals. This gives

    14,650,044 ≤ Σ L ≤ 23,673,051.

The corresponding mean electric work on these trails
in a compatible unmarked replay lies between 3,662,511
and 5,918,262.75. This bound uses counts alone. It
provides no individual routes or interference readings
on that cut. The comparison covers one primary pass.
It establishes neither a lifetime on a calibrated
observer clock nor a particle species in three dimensions.
