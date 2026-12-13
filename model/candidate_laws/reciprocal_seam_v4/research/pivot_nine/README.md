# Can a prepared nine lose its last pair?

**Yes. Two bare pivots per triple separate the pair with certainty. One pivot per triple reaches the same end with probability 2⁻⁴⁴⁷.** These are two supplied schedules on an open path. Neither measures spontaneous breakup.

[Replay](study.py) · [Tests](test_study.py) · [Circuit](../pivot_gate/circuit.py) · [Path enrolment](../tie_code/PATH.md) · [Signed preparation](../tie_code/README.md)

Use the 456 active seats starting at observer 1557807087 and ending at 1557806850. Hold companion 1557806862 beyond the right end. The mounted replay checked all 456 contacts including the companion against My Passport release `20261203-electric-seams-v1`, Level 202, radius 7904, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. This is a new simulation on that wiring.

Supply the signed N or P preparation on seats 0–8, the balancing weak label at the companion, and all other sites vacant. Use zero incoming flux on the left and the prefix charge in thirds on each cut. Keep all links outside this path parked. Include the circuit's electric writes. Omit phases between pivots, payment tests, copies and other evolution. At the end compare all loads and the two signed boundary readings around the final pair. Every released outcome counts.

## One left-to-right sweep

For j = 0,…,453 visit (j,j+1,j+2) once or twice consecutively. The first seven triples are full. Starting at j = 7 the active configuration is (a,b,0) with a and b singles. Two visits give (0,b,a) and subtract the charge of a from both link readings. The pair can repeat the step. After 447 advances seats 0–6 remain occupied and seats 7–453 are vacant. Observers 1557806851 and 1557806850 receive the original last two labels in reversed order.

One visit gives equal probabilities of advancing and staying. A stay leaves the next middle vacant and every later pivot inactive. These alternatives end with different load patterns, so the probability of at least k advances is 2⁻ᵏ through k = 447. There is no intermediate measurement.

| Charge of the moving two in thirds | N | P |
|---|---:|---:|
| −2 | 5/9 | 1/9 |
| +1 | 1/9 | 5/9 |
| +2 | 1/3 | 1/3 |

The table gives the joint result with arrival for the two-visit schedule. Multiply by 2⁻⁴⁴⁷ for the single-visit schedule. The cut difference measures the pair charge. The two charge classes are distinguishable despite identical load probabilities.

## Why the load comparison loses the labels

A pivot moves a single two seats across the other parity. Among the even seats and among the odd seats separately, occupied labels cannot pass. At fixed initial loads, a final load pattern therefore fixes the transport of every label, for **any** predetermined sequence of bare pivots on this path. The prefix rule fixes the final link readings as well. All routes to the same loads act by the same isometry on the initial labels with their links. Only the scalar stay and move amplitudes need to be added. This proves label-independent load probabilities even for coherent signed inputs. The replay combines electrically identical colour terms and checks the actual circuit. The tests also propagate a shorter sweep without combining paths in advance.

The supplied sweeps rule out compulsory nine-tag confinement by this gate alone. A lifetime under a specified free schedule, a work price and a mass comparison remain separate questions.

Run from the research repository root. Omit `--mounted` for deposited receipts alone.

    m=model.candidate_laws.reciprocal_seam_v4.research.pivot_nine
    .venv/bin/python -B -W error -m "$m.study" --mounted
    .venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_study"
