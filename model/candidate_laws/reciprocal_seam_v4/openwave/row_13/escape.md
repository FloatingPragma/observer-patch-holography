# Can a free release reach two neutral fragments at minimum price?

**Yes, for every coherent choice of the six signed launch amplitudes tested here.** At count 20, over 37 launches per million pass the complete terminal test even for the least favourable choice in the simulated bank. The two holders at the centre both report a vacancy. Each side carries a neutral, three-colour alternating signal, and the active comparison costs the least possible price. An observer who checks only the vacancies gets at least 67,400 passes per million.

The distinction matters for [row 04](../row_04/SCOPE.md) and [row 13](README.md). A private answer can survive in two fragments. This experiment resolves a separation of two vacant holders on an isolated path. It establishes neither the escape of the fragments to infinity nor a lifetime, a conserved binding energy or a violation of the scoped persistence proof.

[Question and controls](escape_plan.md) · [Calculation](escape.py) · [Terminal predictions](escape.json) · [Independent propagation](test_escape.py) · [Action and return data](memory.md)

## One launch and one release

Use release `20261203-electric-seams-v1`, Level 202, radius 7,904. The manifest SHA-256 is `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Take the [twelve-holder path](../../research/common_source/motion.py) including the end leg. Number holders from 0 at 1557806156 to 11 at 1557806862 in the order in the receipt. The two middle receivers 5 and 6 are 1557804864 and 1557804352. The source supplies the wiring and the priorities. All launch phases, isolation and analysers here are supplied for simulated follow-ups. No such detections are claimed in the archive.

Place vacancies at 0 and 11 and the compensated ten at 1…10. Use zero exterior, parked faces and all eleven internal contacts. With charges in thirds, each of the three triples has two colours C (+1) and one weak member, upper U (0) or lower L (−3). In N one triple has U and two have L, with a final U at 10. In P one has L and two have U, with a final L. This companion moves too. Identify the minority triple as A, B or C in order, giving six orthogonal launch columns. Within each column sum over the 27 weak-seat choices a,b,c from 0 to 2 with amplitudes (−1)^(a+b+c)/√27. Use the same [48-term signed colour tensor](../../research/contact_price/SPLIT.md) on the six colour slots in order and the corresponding prefix flux writes. The left choice in the table below has amplitudes (0,1,−1)/√2 on the minority positions. The bound allows arbitrary coherent combinations and mixtures of all six columns. It does not select their occurrence in a settlement.

One sweep consists of four aligned counts on the holders' continuing records from release, including waits. By left endpoint the contacts are

    (8,4,0)    (9,3,7,1)    (6,10,2)    (5).

Use the [registered comparison](../../SPEC.md#the-local-comparison) on every visit. Apart from the terminal tests, leave all alternatives coherent. Start fresh copies for each stop. The earlier [distant fragment test](../consensus/BREAKUPS.md) booked exchanges and filters. Here there is no intervention in flight.

## The price that the observers can certify

At the fourth matching the instantaneous generator in phase units is

    H₄ = Σ F²/108 + (π/4)(I − S₅),

where F is the electric reading on each cut and S₅ exchanges the middle pair including its write. After each of the eight charged arrivals in order, the prefix sum is congruent to the arrival number modulo four, since +1 and −3 agree modulo four. The squared readings are bounded below in order by 1, 4, 1, 0, 1, 4, 1, 0, including the final exterior zero when necessary. Neutral arrivals can only add to the sum. The exchange term is positive semidefinite. Hence H₄ ≥ 1/9 on this whole inventory.

Require the two middle vacancies and Σ F² = 12. Neutral slots are then possible only at a zero prefix. Each five-site side has exactly four charged members, necessarily CLCC or CCLC, and U on either end. These are 4 × 4 = 16 alternatives. The middle contact acts on two vacancies, so **every successful term attains 1/9**. Other matchings act on different contacts. In particular this detector does not certify a minimum conserved over a full sweep.

Finally on each side ask for the alternating combination of the three colours, preserving all permutations until this comparison. Its projector is the common minus space of the two adjacent colour transpositions. This test commutes with the signed pattern. No colour names are copied. The receipt gives probabilities for the middle gap alone, adding the price condition, and requiring both colour signs as well. The last event is the one below. Misses count.

## Which stops and how often?

Even allowing every possible swap, the fastest inward paths for the vacancies use counts (1,2,3,6,9) from the left and (3,6,9,10,11) from the right. No earlier joint detection is possible. The fourth matching preserves the test, so counts 11 and 12 agree. These are exploratory stops. All entries are predicted **per million launches**, rounded.

| Holder count | Lowest over all inputs | Highest over all inputs | N left | P left |
|---:|---:|---:|---:|---:|
| 0…10 | 0 | 0 | 0 | 0 |
| 11 and 12 | 0.175 | 10.415 | 1.109 | 3.200 |
| 16 | 14.939 | 583.001 | 77.222 | 118.433 |
| 20 | 37.340 | 610.699 | 85.507 | 255.555 |

Block the two contacts entering the gap from the outside (4 and 6). This gives zero. Turn off only the electric term, keeping the final charge test. At count 20 N left rises to 336.981 and P left to 1,823.187 per million. Across all six inputs the difference of the probability forms has both signs. The electric term changes the reading, with no universal direction. The controls are separate operations.

## How 36 binary frequencies suffice

Let X map the six columns into the 16 final alternating pairs. A success frequency on a normalized input x is x†Gx, G = X†X. Ask the same yes/no question on each basis input and the normalized pairs (eᵢ+eⱼ)/√2 and (eᵢ+i eⱼ)/√2. If pᵢ and pⱼ are the individual rates, subtract their mean from the plus rate for Re Gᵢⱼ. Subtract the quarter-turn rate from their mean for Im Gᵢⱼ.

The receipt stores these 36 numbers in trillionths at counts 12 and 20. Integer leading principal minors certify G > c I with c = 0.17 and 37 per million respectively for those rounded banks. Any absolute error ε per frequency, including calibration, rounding and modelling errors, changes a diagonal by at most ε and either component off the diagonal by 2ε. Thus the operator error is at most (1 + 10√2)ε < 16ε. At count 20 an error of 10⁻⁶ still leaves a uniform bound above 21 per million. At 12 an error of 10⁻⁸ leaves over .01 per million. These are required precisions. The simulation gives numerical predictions, with a second basis and direct complex rotations checked independently. No formal error enclosure of the propagation or experimental counting precision is assumed.

A stronger apparatus could keep the whole successful subspace coherent, with a single yes/no flag, and calibrate the complex X including its relative phases. For any c below its squared minimum singular value, the filter √c (X†X)⁻¹X† is a contraction. Composing the two operations returns **any** private input with probability c independent of that input. This implication needs coherent access to both fragments. Resolving the 16 alternatives separately and keeping a table of frequencies would not implement the filter. Unconditional recovery and continuous compactness remain separate tests.

## Replay from the repository root

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -W error -m "$m.escape"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_escape"
~~~

Add `--mounted` to the first command to check the local release. The independent test builds the five colour directions from all pairs of determinants and applies two-word rotations to a complex superposition of all six inputs. It also checks causal reach, blocking, the frequency certificate and the recovery filter.
