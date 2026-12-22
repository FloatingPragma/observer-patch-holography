# Chime, the load records

## 1 · Substrate

These are new preparations on fully enrolled icosahedral spheres. Each oriented triangle is a home observer. Each side from vertex `s` to the next in cyclic order gives its gateway slot `s`. Subdivision bisects edges in the intrinsic triangles. No embedded positions enter. The random preparation samples loads 0, 1 and 2 with probabilities 1/7, 5/7 and 1/7. A separate random permutation supplies distinct ballots. The seven equiprobable preparation labels serve only to choose loads. No species or electric charge is measured here.

Each home visits its three neighbours in descending order of their ballots. This is the local order induced by sorting the two endpoint ballots of each contact high first, then sorting those pairs in descending lexicographic order. At each visit, both observers write both incoming loads and both outgoing loads. Split the sum evenly, giving any extra unit to either end with equal probability. A fresh pseudorandom bit belongs to each contact and visit, with 1 giving the extra unit to the lower address. The seed selects a reproducible PCG64 stream. This implements the rule of *Screen Microphysics*, `thm:fair`, on sharp loads.

Two ready visits are disjoint. Each preserves the other's readiness and records. The highest remaining priority can always proceed. Thus for fixed bits and ballots, *Reality as a Consensus Protocol*, `thm:pass`, applies to each pass. Induction extends the result through the agreed stopping pass. The code checks all local records in two executions, batching contacts as early and as late as the dependencies allow. Exchanging events on the same observer against its ballot order falls outside the comparison.

### The stop signal

An observer marks a vacancy with bit 1 and a double with bit 2. Starting at preparation and after each local pass of three comparisons, it merges its flags with those of its three neighbours, using the previous version of each. The communication budget is the diameter of the supplied contact graph, computed by flooding origin identifiers. After that many versions every home has both bits exactly when both load types occur somewhere. All homes must agree. The shared word is stored once in `stop_flags`. Only 3 calls for another pass. Waiting for this consultation is a declared part of Chime. Versions and comparison counts are separate local orders. Neither gives elapsed physical time here.

A double meeting a vacancy lowers the sum of squared loads by two. All other comparisons preserve it. No double and vacancy coexist at the stop, so at the fixed total this sum is minimal. Given independent ideal coins on a connected finite graph, the stop occurs almost surely. Choose a closest vacancy and double. Their shortest path has only singles inside. In successive passes one can advance a defect by one edge each time, holding other odd units fixed until a strict repair occurs. Any earlier strict repair already counts as progress. The finite graph gives a uniform positive chance of progress in a bounded number of passes. Only finitely many strict repairs are possible. This argument supplies no hard time bound, and a finite seeded run has its own direct certificate. Surplus defects can still move if visits resume.

## 2a · What the observers can read

The final flood copies immutable comparison histories by origin reference. At version zero each home has its own log. Each subsequent version adds unseen references from neighbouring previous versions, preferring the lowest slot on duplicates. This is the journal-ball construction of `thm:journal-ball` with an entire log as the payload. The receipt saves observer 0's first arrival triples of origin, local version and supplier. The simulator checks every receiver reaches every origin. It stores one copy per origin.

Decode `records` with base64 followed by zlib. Each row contains one byte per comparison in local order. Read each byte as four base-three digits, most significant first, representing home input, peer input, home output and peer output. The partner comes from the repeated three-entry row of `partners`. The peer's count follows by finding the reciprocal appointment in its own row for that pass. `events(receipt, i)` returns both counts and the signed change, positive for a gain at home. `verify` checks mirrored readings, continuity, conservation, support, strict repairs and the first stopping pass. `last_pass_gain` sums each observer's last three changes. Turning that reading into a source for a field requires a specified coupling.

### Reproduction

From this directory run the following.

```python
from sphere import settle, events
for level in range(4):
    r = settle(level, 1801 + level)
    print(r["passes"], r["strict_repairs"], r["control"]["unresolved_pairs"])
    print(events(r, 0)[:2])
```

| Homes | Seed | Passes | Strict repairs | Pairs left with fixed odd units | Latest flood version |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 20 | 1801 | 5 | 3 | 1 | 5 |
| 80 | 1802 | 121 | 12 | 8 | 11 |
| 320 | 1803 | 56 | 47 | 29 | 23 |
| 1,280 | 1804 | 402 | 184 | 124 | 47 |

The control keeps the extra unit with its original owner. With the same openings and priorities, one pass removes all adjacent strict pairs and leaves separated defects at every tested level. Repetition changes nothing. The pair count is the lesser of the remaining numbers of doubles and vacancies. These four comparisons test the settling protocol. Field propagation, vacuum preparation and the choice of a clock for field readings require their own evidence.
