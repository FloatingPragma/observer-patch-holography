# Which repair decisions can observers recover?

[Law](../../../SPEC.md#primary) · [Opening histories](PREFIX.md) · [Selection](loads.json) · [Finite proof](interface/FairBits.lean) · [Small-sphere control](audit/loads/README.md) · [Level 202 replay](decisions.json)

**2a · Instrument.** A first-delivery journal transports initial loads. A participant at a service also records both incoming loads at its two named slots. Compare the next such reading at either end of the same contact. We ask whether observers pooling these public comparisons can distinguish stay from exchange. The private mark, electric value and later detector pulse are withheld. The order in this test is local service order. It has no duration calibration.

**2b · Domain.** Use the seven receivers' shared 152,773,440-member set on [v5 Level 202](../../../cloud/receipts/level202-r13952/manifest.json), SHA-256 `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`. Hold initial loads, enrollment and priorities fixed. The [home rule](../../../SPEC.md#instruments) makes every opening journal independent of which odd placements occur. This is an exact limitation of that instrument. The larger history of public comparisons has additional information.

## A guaranteed number of readable decisions

Select a centre $w$ with initial load 0 or 2 and at least two services. Require that all its active neighbours begin with load one. Require the centre, the neighbours and all their own service partners in the shared set. Visit eligible centres in ascending key order. Accept a centre if none of its active neighbours has already been used by another accepted centre. This is one reproducible packing. It need not be largest. It uses only opening loads, membership and attendance. The [counter](loads.cpp) ignores the signed value of every attended service.

| Initial centre | Two active neighbours | Three active neighbours |
|---|---:|---:|
| Vacancy | 2,475,655 | 3,804,998 |
| Double | 2,480,343 | 3,810,855 |

Of 17,087,291 eligible centres the packing selects **12,571,851** with disjoint sets of 32,759,555 neighbours in total. Fix an accepted centre and let $p$ be its first served neighbour.

1. Until its first odd comparison, $p$ stays single. A strict comparison requires a double and a vacancy. Equal loads preserve the single. Thus $p$ has a first odd comparison at or before meeting $w$, which still has its original nonsingle load at that meeting.
2. If it happens earlier, $p$ has a next service no later than its meeting with $w$. Read its new load then. If it happens at the meeting, $w$ has a next service by selection. Read that end instead. No intervening service has changed the load of the chosen reader. The two inputs differed, so either successor identifies stay or exchange.
3. Two selected first peers are distinct. A tie cannot be the first odd comparison for both, since both would then be single entering it. The detector counts distinct services.

**Conditional counting theorem.** Let $M$ be the selected count. Under the registered fresh, conditionally fair primary law, all $2^M$ stay/exchange vectors occur with probability $2^{-M}$ each conditional on the fixed preparation and service order. In particular the opening journals alone cannot predict this vector. Any lossless fixed-length supplement to them encoding the public readings on this family needs at least $M$ bits.

**Proof.** Supply independent fair choices at the scheduled services and ignore choices at non-ties. At each service the previous comparisons and fixed order determine whether a selected peer is facing its first tie and which one it is. For a respective input orientation, complement the fair bit as needed to read exchange. Each selected centre is therefore tagged exactly once, before its bit is read. For any prescribed vector, force its bits at these tagged services. The resulting conditional process has total probability one. Each of its paths has original probability $2^{-M}$ times its forced probability. The Lean theorem `adaptiveFair` proves the finite count for predictable tags. `nextLoad` and `noDoubleFirst` check the local alternatives. The argument above supplies their hypotheses on this preparation.

The selected count is measured from an archive. The probability statement concerns the sharp branch law on fresh copies. The simulator uses a deterministic function of the disclosed seed, shot and contact keys to realize one draw. Giving that function and seed to a predictor would give it a different input. No random entropy is attributed to a fixed file.

## All internal odd contacts

For a served pair with incoming loads $l,r$ and $|l-r|=1$, the two possible outputs are $(l,r)$ and $(r,l)$. The sharp reader can recover the outcome from either endpoint's next incoming load. If both have successors their inferred outputs must sum to $l+r$. This also covers a later contact with an exterior home, because its in-domain end still records the comparison.

If both partners have finished, neither reports a later incoming load. The outcome at such a contact has no effect on another incoming primary load. Subject to access only to the ordered incoming loads and fixed preparation, both alternatives therefore remain indistinguishable. Different doubly final contacts are disjoint. Their outcomes can be varied independently in the fresh sharp law, so if there are $F$ such ties, exactly $2^F$ internal placement vectors agree with the incoming-load records. One terminal load per such contact is sufficient and $F$ binary answers are necessary in the worst case. Signed currents, subsequent bookings and other detectors are outside this restriction.

The [detector](placements.cpp) uses the lower-key reader when both have a successor. It opens one terminal record when neither does, and checks the other end as a control. The [verifier](decisions.py) compares a separately encoded prediction stream with the per-contact draws after detection. A second control substitutes the chosen reader's terminal load for the next load even when later visits could change it.

## Results on the shared set

Of 201,848,905 internal services, 120,654,019 had equal loads, 6,173,399 were strict and **75,021,487** were ties. The 39,506 serviced exits were excluded as targets. The tested register permits a later service at either participant, including with a partner outside the overlap.

| Endpoints with a later service | Stayed | Exchanged | Total | Reading used |
|---|---:|---:|---:|---|
| Two | 15,180,267 | 15,172,780 | 30,353,047 | Both later inputs agree |
| One | 17,494,885 | 17,486,903 | 34,981,788 | That endpoint’s next input |
| Neither | 4,840,927 | 4,845,725 | 9,686,652 | One terminal load with a check at the peer |

Thus **65,334,835** decisions are visible in subsequent incoming reports alone. At this transcript, **9,686,652** additional binary answers suffice and are necessary for the rest within the restricted measurement class. The [check](decisions.json) found zero mismatches across all 75,021,487 decisions against a separate calculation of the recorded simulation draws. Replacing the necessary next load by the terminal one produced 21,265,119 wrong bits and 2,688,094 loads consistent with neither branch. The number of recoverable decisions on this one shot is distinct from the lower bound valid over all fresh branches of the given preparation.

On the preselected centres the detector reads the centre 10,220,347 times and its first peer 2,351,504 times. It finds 6,287,975 stays and 6,283,876 exchanges. On [whole Levels 1–4](audit/loads/README.md) the corresponding detector resolves all 551 selected placements. Some native keys recur across levels with the same seed and shot. The 551 comparisons do not constitute 551 independent draws.

## Reproduce

Use the [joined stream and contact setup](README.md#reproduction), with room for about 2.4 GB beyond those files. The following commands write the selection first, then compute the decisions and controls. The second pass creates a new projection of the ordered load pairs and a separate terminal column in the temporary directory.

~~~sh
python -B -m "$pkg.loads" "$scratch/rows" "$scratch/layout"
python -B -m "$pkg.decisions" "$scratch/rows" "$scratch/layout" "$input/material"
~~~

The hash function for verification receives the production seed 2026120202, shot 0 and ordered native key pair. None is passed to the detector as a source of the placement. The reader uses the keys to identify services and match the resulting predictions. These tests do not reconstruct arbitrary phases, joint quantum operators or particles in a bulk spacetime.
