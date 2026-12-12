# Independent review of the released collective signal

**Verdict.** The observers can certify a hidden three-site load word on the guarded geometry. The earlier reports supply necessary information about the prepared medium. The result establishes a finite classical signal. The same receiver reports arise from a relay of local reactions. No grade or filing gate changes.

## Replay and comparison order

I checked the two digests in [the design](DESIGN.md) against the mounted Level 1 manifest of release `20261203-electric-seams-v1` and the local archive for seed 2026120113. From this directory, `python3 -B measure.py` reproduced [the receipt](readings.json) and `python3 -B -m unittest -v test_released_carrier` passed all five tests, including the compiled Collider comparison.

For a separate calculation I extracted each home's list of enrolled peers from its three positive-depth slots where present. I repeatedly took the lexicographically greatest pair of mutual queue heads and removed both heads. This uses only local orders. I greedily matched opposite home extremes when both were still unused. The 105 services reproduced all 210 endpoint reports and 80 final loads on the archive, with three strict pairs. The two subsequent circuits use changed preparations.

I verified the listed contact order, source diameters three and eight, and separation of each receiver from all three sources. For each circuit all 343 assignments to the three sharp stocks reproduced the terminal bits for their loads. The full terminal histories agreed within each load class and matched all seven deposited examples. These seven words exhaust the possibilities at load three. Their chosen stocks have matching charge. The 42 single-bit errors all leave this code because every accepted bit sum is even. On the first geometry I re-enumerated 852 exterior pair substitutions preserving total charge and load. The 25 on enrolled links gave no active forgery. The other 827 gave 1, 2, 1 and 3 matches for A+, A−, B+ and B− respectively. These counts concern the original four active labels and distinct replacement loads per pair.

## What the earlier observers add

The [sharp record format](../../../coupled/row_schema.json#L46-L50) distinguishes the incoming loads reconstructed from earlier records from the guard's strict or quiet decision. The [writer](../../../coupled/coupled_run.cpp#L132-L145) and [reciprocity checks](../../../engine.py#L42-L60) support this distinction. The decoder can discard every terminal's reconstructed peer load, which would otherwise refer to the intermediate after the hidden contact.

On each guarded arm the witness has the intermediate's certified home extreme at its first enrolled contact. The witness has a single and the comparison is quiet. Only the hidden source can meet this intermediate before the terminal. A terminal entering with the opposite extreme sees strict exactly when the intermediate kept its extreme. Thus quiet certifies the hidden reaction. The first two enrolled comparisons at the source are precisely these two arms. The two decisions determine its original load, including the case of two strict terminal decisions for a source single.

I enumerated the reduced reader independently. The following Python uses the local fork only. The two arms are ordered positive then negative. Incoming witness and terminal loads can be arbitrary, including changes made earlier in their own histories.

```python
from collections import Counter
from itertools import product

for first in (0, 1):
    certified, suppressed = Counter(), Counter()
    for s, x, y, b, c, z, w in product(range(3), repeat=7):
        if (b, c, z, w) != (2, 0, 1, 1):
            continue
        # A single witness leaves either intermediate untouched.
        a, t = [x, y], s
        for k in (first, 1 - first):
            if {a[k], t} == {0, 2}:
                a[k] = t = 1
        # Each terminal reports just its own incoming load and decision.
        plus, minus = abs(b - a[0]) < 2, abs(c - a[1]) < 2
        if plus and minus:
            continue
        decoded = 1 + int(plus) - int(minus)
        suppressed[s, decoded] += 1
        if (x, y) == (0, 2):
            certified[s, decoded] += 1
    assert certified == Counter({(k, k): 1 for k in range(3)})
    assert suppressed[1, 0] == suppressed[1, 2] == 2
```

Across 4,374 assignments, each order accepts one certified case per true load and no wrong label. Without the two earlier home values, two cases per order falsely identify a single as a vacancy and two as a double. Even with the certificates, an extra contact at the intermediate with the opposite extreme after the hidden comparison can simulate either sign from an idle source. This last control changes the calibrated order.

## Why further guard reports cannot remove the ambiguity

There is a general obstruction for sharp primary services on a fixed order. Pick any subset of strict edges incident to a hidden set of sources. At preparation replace the two endpoints of each picked edge by one upper and one lower weak single. This preserves total load and the declared charge. The edges are disjoint since both endpoints become permanent singles at their first strict contact. Every earlier contact of either endpoint was quiet and stays quiet with a single. At the picked edge itself the replacement suppresses the reaction. The outgoing loads are again both one. Induction in service order leaves every other decision unchanged.

Consequently all owners outside the sources and their enrolled neighbors retain **every own-load and guard report**. The same conclusion need not hold for peer loads, signed changes on the removed edges, or a separate later field measurement. When every source extreme reacted, this construction makes every source a single. In both circuits I removed all such edges for each of the 343 stock triples. The counts with zero, one, two and three removed edges were 125, 150, 60 and 8 per circuit. All own-load and guard records agreed at all 71 and 70 remote owners respectively. Even the six full terminal books agreed. In the guarded circuit a required earlier home report differed in every case with a removed edge. This proves a need for additional information on the stated unknown-background class. It does not prove that six witnesses are minimal.

## Identity and scope

The [hidden-record argument](PROOF.md) holds for fixed independent exterior preparations and retention of the source stocks and incident collars. A strict sign reconstructs a unique original extreme and an untouched stock retains its original code. Orthogonal hidden supports remove cross terms on tracing out those records. A single's code never changes the remote output at fixed load. The tighter matching bound also requires withholding incoming reports on the cut. The phase conclusion concerns the linear extension of these completed columns.

The all-single colour control has no strict contact. A fixed decoder receiving an upper weak single has reference overlap 1/9 for a maximally entangled three-colour input. Directly composing the exchange permutations in the independent order takes 9 through 6 to 20. All three colours have the same charge, so this changed process preserves coherence through identical link changes and gives overlap one. These are predicted comparison probabilities. The earlier [one-stock control](../one_body_or_relay/README.md) and [alternating path](../free_matter_identity/README.md) remain consistent. The new code identifies the origin of a disturbance. It supplies neither a transported stock identity nor a calibrated flight time. No claim about freely persistent matter, mass, oscillation, interaction strength or dispersion follows on this evidence.
