# Can the other homes predict an entire missing journal?

[Fold](../README.md) · [Plan](PLAN.md) · [New releases](release.py) · [Blind reader](recover.py) · [Surface survey](README.md)

**2b · Shared events.** Yes, for the complete launches on the two native screens. Each time, the reader saw only the first two additions at the other homes. It predicted every sign and its place in the missing home's ordered groups. The held reports were fresh readings of signals already available elsewhere. This tests where the signals arrive together. It gives no advance knowledge of a new source's random sign.

## A launch and a name

**1 · Substrate.** Use [Fold's full address exposure](../test_architecture.py) on 20 or 80 homes. Give every active address its own X pole and Z question. The native two-line contest chooses a sign for each one. The two authors expose it, compare their reports and forward them by [Fold's ordinary delivery](../law.py) to settlement. This is a supplied experiment with many independent preparations in one launch. The installation selects which addresses are active. A single-signal release would leave no timing comparison inside a book. The final law remains open.

Each home may recognize a recurring entry locally. To identify a stream across homes, use its 48 measured signs in order as a temporary name. Abort on a collision. In the ideal independent experiment the chance of any collision among 240 streams is at most $\binom{240}{2}2^{-48}$. Here every name was distinct. Repeating each launch with reversed service gave the same deliveries.

On release 49 retain just each home’s ordered list of nonempty additions. An addition contains temporary names paired with the new signs. The [reader](recover.py) has no address numbers, service rounds, neighbour lists or positions. The apparatus retains the correspondence with local handles to register later challenges. The new sign is different data from the identifying string.

## Hide one home

Give the reader all other homes' first two additions and the identity of the missing respondent. Repeat with each respondent missing.

1. Every stream occurs at two authors in the first additions. If only one is visible the other must be the missing home. Join the two respondents. Check a connected graph of degree three. The two authorship directions share a link.
2. Enumerate every circuit of length five or six through the two authors. In each candidate take the next home beyond each end. Require exactly one circuit whose two next recipients, after removing the hidden home, agree with the reports in the second additions. Completeness of the launch ensures every home has a first and second addition.
3. Predict the order at the missing home. On the circuit, count links to the nearer author. Outside it order the reports by two plus the link distance to the circuit. Sort distinct counts and combine ties. This uses the candidate rule for two local transfers and subsequent export. No service index enters the reader. Compare the direct alternative that counts links to the nearer author with no circuit stage.
4. For the surface take each recovered circuit as one vertex. A home names a triangle of three vertices. Verify every side has two triangles, the side contacts reproduce the recovered graph, each vertex link is a single cycle and the Euler characteristic is two. Thus this finite incidence surface is a triangulated sphere. It has no chosen orientation or physical metric.

| Homes | Vertices, sides, triangles | Nonempty additions | Entries checked | Wrong group on the circuit rule | Wrong group on direct export |
|---:|:---|:---|---:|---:|---:|
| 20 | 12, 30, 20 | 6 at every home | 1,200 | 0 | 840 |
| 80 | 42, 120, 80 | 10 at 20 homes, 12 at 60 | 19,200 | 0 | 13,320 |

The comparison includes all signs and ties. There are 42 errors per small home on direct export. On the refinement there are 162 at each of 20 homes and 168 at each of 60 homes. The folds share data. These are exhaustive checks of a finite table. They supply no sampling claim about other screens.

## Separate counters

**2a · Observer measurements.** Can a smaller launch preserve each home's local indices? Choose sets of streams that intersect every addition in the calibration, with no stream shared by two sets. The question is a finite covering problem. For each stream and set choose a binary membership. Its sum across sets is at most one. For each addition the sum of memberships of its streams in each set is at least one. The fixed [covers](calibration.json) came from integer feasibility on these constraints. The [checks](sparse.py) validate every intersection and disjointness directly. No solver decision enters the proof.

Three disjoint sets of 20 work on the small screen. An addition of size three rules out four. Four sets of sizes 61, 59, 61 and 59 work on the larger one. Its smallest addition has size five. The five-set search reached its time limit. Its feasibility is unresolved.

In [new experiments](PANELS.md) activate the first two sets separately. First launch a counter alone. Then for each stream outside that set add just that one test signal and issue a new launch. Each receiver counts its own nonempty additions and records which one contains the test signal. Each counter alone intersects every original addition, so independent delivery predicts the same signal index as in the original full service. Check the actual releases and every receiver's sign. Where both experiments add the same signal, use matched proposals as a control.

| Homes | Ordinary launches | Signal indices | Indices checked on both sets | Later readings shifted by removal |
|---:|---:|---:|---:|---:|
| 20 | 82 | 1,600 | 400 | 31 |
| 80 | 362 | 28,800 | 9,600 | 171 |

All indices agreed. A missing group breaks the count. At home 0 silence the members of the first set that arrived in the second addition. Repeat the test of every later signal outside the set. All 202 of these reports move one position earlier while keeping their signs. A shorter wait and an omitted group could be confused by a reader who sees only the index. The sources are disjoint. The counters still share the launch policy and routing mechanism. Equal counts cannot calibrate a common physical second.

## Custody

Use the [replay command](README.md#replay). On 20 homes the first 49 launches start at seed 550000000. On 80 they start at 560000000. The separate sets start at 570000000 and 580000000 respectively, with the counters alone first, then one seed per stream in name order. Each full release digest hashes the ordered representations of the receiving home, service index and sorted entries of every page. The raw indices occur only in this integrity check. The archive digest hashes the ordered binary release digests. The sparse digest hashes one digest per test stream including the initial empty choice. Each such digest covers the applicable sets in order then any removal trial. Service reversals must match before the reader is scored.
