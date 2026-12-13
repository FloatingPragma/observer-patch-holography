# Do close pairs on a line stay close on the whole contact graph?

At release and after 1, 2, 4, 8, 16, 32 and 64 passes, the holders read
their local load on separate preparations. Observer 0 collects the labelled
records, identifies the two occupied holders and counts the shortest
offered-contact path between them. Every preparation contributes, including
outcomes off the launch path. These are predicted terminal load records.
The electric meter alone cannot distinguish either upper from a vacancy.

[Charged partner](CHARGED.md) · [Trial](study.py) · [Every probability](result.json) · [Independent first pass](test_study.py)
· [Line comparison](../pair_band/) · [Preparation limits](../pair_cap/)

## Use the same contact map

The input is release `20261203-electric-seams-v1`, Level 1, seed
`2026120113`. Mounted manifest SHA-256
`af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`.
The [source check](../work/source_check.py) pins the corresponding deposited
archive and checks the mounted files. Only the 80 holders, 105 enrolled
contacts and their local priority orders come from the archive.

On fresh copies supply two identical neutral uppers and 78 vacancies, all
fields, reserves and other labels zero. Use the [three line preparations](../pair_band/projection.py)
on the geodesic 0, 3, 1, 25, 66, 67, 64, 46 in that order. Position zero
is even for the line comparison. SHARP occupies 0 and 3. SEVEN requires
seven preparatory visits. PACKET uses supplied phases. There is no strict
birth of two neutral uppers in this trial. Their identical charges keep all
exchanges affordable. The two occupied sites are unordered. The preparation
uses no additional exchange sign for two equal loads.

One pass offers each contact once, with incident ties visited in increasing
archive priority. Equal priorities are disjoint. Each holder counts complete
lists of its own local contacts. A terminal comparison uses the cut after
each list has repeated the specified number of times. Repetition beyond the
archived pass is supplied. Neither pass number nor path length is calibrated
as a physical time or distance.

## What the readers could distinguish

On coherent release every vacancy–upper comparison applies
`T = (1−i)I/2 + (1+i)S/2` with S the swap. Equal loads stay fixed.
The control dephases in the joint load basis at release and after every
visit. This exactly averages the two probabilities at each tie. It retains
the same initial load distribution and discards phase information. Both
calculations keep all 3,160 possible pairs. Each visit mixes 78 pairs of
alternatives. No terminal result feeds a later trial.

For calibration, hold the second upper at 46 and offer only 12–16 with
12 occupied initially. At zero, one and two visits the probability of
finding the upper at 16 is (0, 1/2, 1) coherently, (0, 1/2, 1/2) dephased,
and (0, 0, 0) under the original completed service. A probability error below
1/4 separates these controls at the second visit. The original service is
the identity on every pair of local labels in this experiment. **Given the
same supplied launches**, both range probabilities under that service stay
at their initial value of one.

| Probability of separation at most four | SHARP | SEVEN | PACKET |
| --- | ---: | ---: | ---: |
| Release, all trials | 1 | 1 | 1 |
| All contacts, 4 passes, coherent | .329440 | .337198 | .279402 |
| All contacts, 4 passes, dephased | .521853 | .435599 | .418201 |
| All contacts, 16 passes, coherent | .274626 | .262999 | .271188 |
| Only seven geodesic edges, same priorities, 16 passes | .795818 | .916775 | .921873 |
| Alternating 80-seat line, 16 passes | .386187 | .644202 | .976430 |
| All contacts, 64 passes, coherent | .264696 | .272258 | .260018 |
| All contacts, 64 passes, dephased | .272409 | .272481 | .272664 |

The geodesic-only control confines the launches to eight seats, where 22
of 28 possible pairs already pass. The line control starts on seats 36
through 43, with even bonds then odd bonds per pass. Through 16 passes the
32 layers cannot reach the ends. Later line readings include possible
boundary effects. All calculations report probabilities rounded to twelve
decimal places in the replay. A fresh comparison at four passes with
absolute error below .06 per PACKET reading can distinguish coherent and
dephased full-graph predictions.

Uniform sampling of two distinct holders already gives 862/3160 within
four contacts and **1659/3160 = .525 within six**. At 64 passes the three
coherent six-contact readings are .515097, .526426 and .509707. A majority
at that range can arise from the graph geometry alone.

The strong line retention of this packet fails to transfer to this
unrestricted schedule. These measurements leave open other launches,
calibrated physical separation, long-time behaviour and whether a bound
component persists. The line and sphere differ in both contacts and visit
order. A low close-pair probability alone cannot establish breakup.

## Replay from the repository root

    p=model/candidate_laws/reciprocal_seam_v4/research/tie_sphere
    .venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.research.tie_sphere.study --mounted
    .venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true "$p"

Omit `--mounted` to replay from the pinned deposited archive alone.
