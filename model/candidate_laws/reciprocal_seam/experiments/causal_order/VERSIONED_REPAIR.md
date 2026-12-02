# Schedule-independent repair of shared observer histories

Reciprocal Seam v2 permits two primary material dependency links. Its booked terminal comparisons can carry and return stock, but they end without renewing a repair. We tested a change to the classical observer interface that uses each completed comparison as input to another. **An observer appends the newly discovered readings in its neighbors' previous local versions, then makes its completed version available on the same enrolled seams.** The construction uses local appointments. An observer can advance as soon as its own neighbors supply the requested versions. [Registered depth bound](DEPTH_BY_LEVEL.md) · [Executable extension](versioned_repair.py)

## Exact domain and rule

Fix a completed v2 primary preparation on a finite, mutually enrolled gateway graph. Each observer starts with one address-tagged sharp home reading. Its first enrolled comparison recorded that value at both ends. An isolated observer retains its preparation seal. The protected boundary consists of the original readings, observer and gateway identities, port order and frozen enrollment. The public record includes each observer's successive discoveries, their values and supplying versions, and a final closure receipt. Logical versions identify the number of completed local comparisons. Only the queue and order of independent deliveries are hidden.

1. Version zero holds the observer's own tagged reading.
2. To make version r, read the observer's version r−1 and the same version from each enrolled neighbor. A neighbor that already certified closure can supply its last immutable version. Append each previously unseen reading once. Where several ports supply the same new tag, the lowest native port slot is its recorded supplier. Store the supplying observer, version and sharp value.
3. If the comparison adds no readings, record the closing version and seal the local history. Later read requests return the retained catalogue. Retry delivery of an existing version does not append a public event.

The proof uses one distinct origin per native observer, including equal-valued readings at distinct observers. With those preparations, the catalogue at version r consists exactly of the origins within r enrolled gateways. The claim follows by induction from the neighborhood union. A shortest path to any more distant observer contains someone at every intermediate distance. There can be no empty arrival layer followed by a new arrival. Thus observer i makes exactly eᵢ productive updates and then seals, where eᵢ is its greatest distance to any observer in its enrolled component. No observer needs to know eᵢ or the sphere size.

## Discharge of Definition 3.5 and Theorem 3.9

Take the finite quotient Q to be the reachable tuple of public journals for this fixed boundary. Consistency means that every observer can return each original reading in its component, with its specified discoveries and suppliers, and that each local history has certified completion. Transactions append to a single owner and version. On the finite instance, the owner and version order gives a total order of candidate transactions for the theorem's canonical operator. A worker's schedule never enters a reading or its supplier identity. [Finite quotient presentation and normal-form theorem](../../../../../paper/reality_as_consensus_protocol.tex)

| Theorem premise | Witness for this construction |
|---|---|
| Protected boundary | A commit writes one fresh journal entry or one seal. It cannot replace the original values, addresses, port slots or enrollment. |
| Strict finite descent | Count Σᵢ(eᵢ + 1) minus the total number of productive entries and final seals already committed. Every accepted transaction decreases this nonnegative integer by one. |
| Local diamond on the public journals | Two different enabled commits have different owners. Each reads immutable earlier versions and writes a fresh owner slot. Executing one leaves the other's required versions, chosen supplier and returned values available. Both orders append identical public entries. Only one next version is enabled at a given owner. |
| Consistency exactly at irreducibility | If any history is incomplete, take an unfinished owner with the least next version. Every enrolled neighbor already has its required previous version or a closure certificate. That update or seal is enabled. Once every owner has sealed, the distance identity gives complete component agreement and no further commit is enabled. |

Theorem 3.9 therefore gives one complete **public history per observer under every maximal accepted schedule**, for every finite graph in this domain and fixed preparation. This includes the agreed intermediate contents and selected suppliers because they belong to Q. Strict descent and the local diamond are proved for those entries themselves. A scheduler that can spend forever on empty polls additionally needs the paper's weak-fairness premise to reach the endpoint. The replay executes an atomic semantic append. A distributed implementation would need to preserve the version checks and one-time seal across retries.

This discharges the history-confluence step in the observers paper's augmented normal-form argument. Its full Theorem C.1 also calls for observer registry descent, observer-algebra and chart naturality, and a calibrated affine clock bound. The local version number here measures enrolled gateway distance. Converting it into elapsed proper time requires a clock comparison. [Finite observer-clock certificate](../../../../../paper/observers_are_all_you_need.tex)

## Experiments

The registered 320-observer preparation supplied 411 mutually enrolled seams in components of 317 and three observers. Eight distinct dispatch orders returned one identical public journal with 7,540 productive updates and 320 seals. The median observer made 23 productive local updates and the maximum was 28. Each received value, supplier port and earlier version was independently checked against distances and the originating measurement. [Full-sphere extension result](versioned_repair_results.json)

We also replaced the previous-version requirement with a lookup of the latest available neighbor versions, keeping the same sphere, enrollment, 320 originating readings and slot convention. Two admissible dispatch orders produced identical terminal catalogues. Observer 0's first comparison contained four readings under ascending priority and 317 under descending priority. The complete journals differed. A separate pairwise union of original seam receipts gave five and 58 facts in that observer's first comparison. These controls exhibit the premise that fails when histories are included in the observable. [Matched version control](versioned_repair_results.json) · [Pairwise receipt control](union_repair_results.json)

On a separate seven-owner continuation we retained an enrolled native six-cycle and one neighbor, withholding five exterior continuation grants. Exhaustive enumeration visited 1,419 reachable prefixes. All 6,964 competing update pairs could be applied in either order with identical values, supplier identities and writer versions. The 122,060,266,651,867,408 complete actor orders had one terminal journal. On 59 prefixes, every reading had already arrived but a closure seal was still pending. This illustrates why completeness for the whole visible journal includes the seals. [Exhaustive verifier](versioned_peaks.py) · [Counts and native preparation](versioned_peaks_results.json)

## A fork with two necessary inputs at reunion

Observer 66's measured load traveled along two disjoint routes, **66 → 67 → 64** and **66 → 1 → 3**. At version two, observer 64 also knew the reading from 51, and observer 3 knew the reading from 12. Neither arm knew the other arm's exclusive reading. At version three, observer 0 recovered both through its enrolled gateways and could compare their sum. Its third gateway also lacked both exclusive readings at the required version. The route for the duplicate reading from 66 has one canonical supplier. Each exclusive input to the joint reading has a distinct, necessary supplier. [Fork, incoming versions and receiving observer](versioned_repair_results.json)

| Native preparation | Reading from 66 at observers 64 and 3 | Readings from 51 and 12 at observer 0 | Sum at observer 0 |
|---|---|---|---:|
| Registered preparation | 0, 0 | 1, 2 | 3 |
| Change 66's initial home load | 1, 1 | 1, 2 | 3 |
| Change 51's initial home load | 0, 0 | 2, 2 | 4 |
| Change 12's initial home load | 0, 0 | 1, 0 | 1 |

Each intervention ran the native v2 kernel again, changed one sealed home load and preserved ballots, enrollment and service priorities. The receiving program obtained the values through the previous-version comparisons. The common source changes both arm records. Changing either exclusive input changes the same reunion observable. [Native intervention receipts](versioned_native_inputs_results.json) · [Receiver readouts](versioned_repair_results.json)

This is a sufficient extension for recurrent classical observations and measurable branching. The size of an enrolled component controls how much each observer can ultimately read. A component with n owners has n² logical owner–origin memberships at closure. The implementation assumes expandable record storage. A proposed fundamental law would need a local capacity or compression construction and a demonstrable coupling from an incoming reading to the next native material measurement. The experiment does not establish a particle propagation law, a physical clock, or minimality among all repair laws.
