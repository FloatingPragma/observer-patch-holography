# Three vacancy arrivals with the extra contact active

**OW-04 · 2a and 2b.** The [four detectors](FIELD_RANK.md) still
resolve three independent changes of the vacancy distribution when
284 also exchanges with 287. Ask at **284's fifth visit**, before its
sixth. The complete contact past of the four readings fits on an
eleven-home tree. No contact earlier on either participating clock
is dropped. A release of the entire cyclic component remains open.

[Indexed records](field_prefix.json) · [Reader and replay](field_prefix.py) ·
[Tests](test_field_prefix.py) · [Release law](../../SPEC.md#release-and-detection)

## Which contacts enter?

Use shot 0 of Level 202 v5 job `20261216-v5-r13952-02`, [manifest](../../cloud/receipts/level202-r13952/manifest.json)
SHA-256 `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`.
Add 1,565,594,000 to the short names. The archive supplies terminal
loads, charges, oriented fields and the order of contacts. On fresh
copies of this sharp branch repeat the enrolled contacts between
vacancies and singles. Use the inherited local orders. At each
detector stop, include every earlier contact at each end, recursively.
Discard unenrolled links and edges to residual doubles before counting.
The resulting union has the following edges in local priority order.

| Service rank | 7 | 8 | 9 | 10 | 12 | 15 | 20 | 23 | 27 | 28 |
|---|---|---|---|---|---|---|---|---|---|---|
| Ends | 277–298 | 298–299 | 298–301 | 277–285 | 285–287 | 273–284 | 273–275 | 277–279 | 284–287 | 274–275 |

The sharp links in these orientations are zero except −1 on 274→275.
J (274) is the only vacancy here. The fifth 284 visit requires 17
contacts. The final B+ and J readings add the second 274–275 contact.
Both earlier visits to 284–287 occur. The supplied activation is this
finite tree with fixed exterior, matched continuing visits and work
supply. On the full graph, earlier disjoint activations or different
waits could change phases. The bounds below only use local order, the
registered turn on a visit, and the absence of another transfer route
in the measured past.

## What is measured?

On separate copies each home asks whether it is vacant at its own
specified visit. Use all attempts. The following are **simulated**
probabilities for the registered disjoint layers of the eleven-home
tree with colour 1 for all positive singles. No intermediate location
is read. The visits are in detector order.

| Visits | B− (284) | B (273) | B+ (275) | J (274) | Outside |
|---|---:|---:|---:|---:|---:|
| 0,0,0,0 | 0 | 0 | 0 | 1 | 0 |
| 2,2,2,1 | 0 | 0 | .499789 | .500211 | 0 |
| 3,4,3,1 | 0 | .249785 | .250004 | .500211 | 0 |
| 5,5,4,2 | .124765 | .125020 | .588280 | .161935 | 0 |

These visit tuples are consistent cuts, ending after layers 4, 6
and 9 of this replay. The code verifies each local prefix separately.
The last cut is partway through list three. At the second cut J has
only one visit, so this row cannot be compared directly with two
complete lists of the four-site experiment. The sparse calculation
applies the native one-link exponential on each disjoint active pair
and the electric phase on every idle link. It adds amplitudes only
at identical stocks and fields on the fixed tape.

## Lower bound independent of colour and waiting phases

The vacancy can first reach B+ at service 28 in list one, B at 20 in
list two and B− at 15 in list three. Each next contact has already
passed in the preceding list. The source endpoint has no intervening
contact after receiving the vacancy and before this next step.
No vacancy can leave the four detectors until a **later** 284–287
visit. The [support check](test_field_prefix.py) includes all earlier
contacts outside the four. Consequently the outside bin is exactly
empty for these cuts in this experiment.

At each first arrival the destination cannot already be vacant. Each
input with the vacancy at the sending end gives a distinct exchanged
word and links. There is no incident amplitude on the reverse arm
to interfere with it. For outward field E from the occupied destination
toward the vacancy and stock charge q in thirds, the exchange changes
E to E−q. The absolute change in squared field is at most 15, 33 and
57 respectively. Indeed the initial E values are 1, 0, 0. The links
have had 0, 1, 2 prior visits, each changing E by at most four, and
$q\in\{-3,0,1\}$. Other electric terms are common to the two orders.

For bound L, write $g=\pi/4$, $w^2=g^2+(L/216)^2$. The hop probability
is at least $(g\sin w/w)^2$ since sinc decreases here. Sum over the
orthogonal incident words and multiply the three successive bounds.
The running products exceed **.49916, .24755, .12081**. These bounds
use no choice of positive colour or relative waiting phase.

In each of the [28 World views](../world/README.md), take the four
marginals at each cut and evaluate

$$
M=\sum_{h\in\{284,273,275,274\}} p_h (X_h-X_{274}).
$$

The outside bin has score zero. This measures a four-detector moment,
with no assignment of positions to other vacancies elsewhere. In order
B+, B, B− the three coefficient rows are triangular with those first
arrivals on their diagonal. The corresponding three coordinate
differences have absolute determinant four in every view. Thus the
absolute determinant of the three changes from launch exceeds
**.0597**, or **.0515** allowing .01 absolute error on each rate and
retaining the proved causal zeros. These are conditional tolerances.
No physical length, proper time or individual trajectory is inferred.

## Why stop there?

A second vacancy at 293 has a possible route through 301, 298, 277,
285 and 287 to 284. Its earliest ordered contacts on this route have
ranks 13 in list one, 9 in list two, then 7, 10, 12 and 27 in list
three. The last is 284's sixth visit. This is a causal warning, not
a computed amplitude on the full graph. The graph already contains
the cycle 277–298–299–296–276–279–277, outside the specified finite
tree dynamics. Some exterior homes also share opening counts and
projections. Their named records suffice for this local order check.

The receipt records material row indices, first 14 bytes, electric
rows, neighbours with terminal loads, and the indexed packed
[seven-receiver openings](../../research/holography/receivers/stream.py).
From the repository root run

~~~sh
p=model.candidate_laws.reciprocal_seam_v5.openwave.row_04
python -B -m "$p.field_prefix"
python -B -W error -m pytest -q -p no:cacheprovider --pyargs "$p.test_field_prefix"
~~~

To reproduce the extract with the mounted material and joined stream,
use `python -B -m "$p.field_prefix" --archive "$LEVEL202_FOLDER" --join "$MATCHED"`.
This reads bounded indexed rows and trusts the registered join digest.
