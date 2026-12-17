# OW-04 · Offline replay

From the repository root use Python 3.10 or later with its standard library.

```sh
python3 -I -B openwave/4/v5/headline.py
python3 -I -B openwave/4/v5/test_headline.py
```

[The replay](headline.py) reads only the five local inputs below, totalling
44,344 bytes. It has no download or recording mode. [The recorded run](RECEIPT.json)
gives the environment, two wall times, exit code, output digest and results.
[The tests](test_headline.py) also run the program with Python assertions
disabled on temporary copies. Altering an initial stock, the early report,
a replacement rate, a free reading, a copying gap or the five-home census
must produce a nonzero exit at the corresponding scientific check.

## What comes from the pass

The files are byte copies from the v5 tree. The replay checks the manifest
against SHA-256 `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`
and the central catalogue against that manifest.

| Input | Source and use |
|---|---|
| [manifest](data/manifest.json) | [Level 202 run](../../../../../../../model/candidate_laws/reciprocal_seam_v5/cloud/receipts/level202-r13952/manifest.json), seed 2026120202, shot 0 |
| [central](data/central.json) | [Central contacts](../../../../../../../model/candidate_laws/reciprocal_seam_v5/cloud/receipts/level202-r13952/catalogue/central.json), four route checks and the graph for choosing guides |
| [panel](data/panel.json) | [Bounded extract](../../../../../../../model/candidate_laws/reciprocal_seam_v5/openwave/row_04/panel.json), 22 home records and five deliveries of initial loads |
| [custody](data/custody.json) | [Route and release output](../../../../../../../model/candidate_laws/reciprocal_seam_v5/openwave/row_04/custody.json), comparison targets |
| [returns](data/returns.json) | [Guide output](../../../../../../../model/candidate_laws/reciprocal_seam_v5/openwave/row_04/returns.json), comparison targets |

The extract is an input. The [extractor](../../../../../../../model/candidate_laws/reciprocal_seam_v5/openwave/row_04/panel.py)
documents the byte offsets and larger publication needed to verify it at source.
This check reads the five joined entries and checks the recorded join identifier.
It does not rehash the full join or Level 202 arrays. The initial deliveries to
observer 0 and the other receivers have separate record counts. The pass supplies
the sharp inputs, outcomes and signed currents. It ends before free release.

## What the fresh comparisons test

**2a · Source.** Close the four terminal records under earlier incident
contacts, then replay all 23 sharp writes using the addressed bits. For
fresh draws sum both equal-weight choices at every contact, counting the
unused bit twice at equal loads and summing over unused collar outcomes.
The guard asks for doubles at C,H and positive singles at F,A. Each row of
`fresh_by_launch_colour` gives H's incoming load at X, F's label, A's label
and the probability per start. A separate index follows T's label through
the arithmetic and checks the early report on every accepted branch. The
observer uses only the report. With T set to 3 even the two final labels
agree across origins. Omitting the early condition admits 7/153 replacements.

**2a · Persistence.** The supplied release holds the exterior fixed and
counts matched visits. Each link sees equal charges with zero internal field.
In units of a common power of two the replay stores integer real and imaginary
amplitudes. One visit fixes the symmetric part and multiplies the antisymmetric
part by −i. Checking both input orders proves two visits swap and four restore
at every age. The 13 saved floating-point terminal readings have an absolute
comparison tolerance of 3 × 10⁻¹². All other numerical comparisons are exact.

For example, after one visit on FA each order has probability ½. A further
visit gives order 21 with certainty on accepted colour-1 arrivals. An unread
order record before that visit gives ½ instead. The score
`|P21 − P12| − P11 − P22` uses all starts. It gives 219/8192 versus zero.
Each of the four rates contributes at most its absolute error to the score.

**Guide control.** A period uses every path edge once in local priority
order. Disjoint visits commute. The guide experiment supplies a single tag
among equal-charge spectators of one other colour. For each of six orders and
four starts, the complete twelve-period column returns with amplitude one.
After a prefix with probabilities pᵢ, the remaining visits invert the prefix.
An unread position copy then gives return probability Σ pᵢ². The replay also
propagates both branches after the first split explicitly. In order 012 from
site 0 the first contact splits the tag. The next contact must be 1. Restarting
with 0 and stopping after the same total of 36 contacts gives ½ even with no copy. The all-length census retains every miss. This test
measures colour recovery on the selected guides. It supplies no proper
duration, binding energy or lifetime outside the release domain.
