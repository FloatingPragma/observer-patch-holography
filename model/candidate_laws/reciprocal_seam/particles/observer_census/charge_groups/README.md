# Does a fractional sum identify a particle?

**All observed charge sums also occur in the independent control.** The frequencies differ. A sum alone leaves ordinary neighbours compatible with the observation. To test binding, follow the proposed group to independent receivers after release and compare joint arrival and separated arrival against a control that can resolve the constituents.

[Design](DESIGN.md) · [Counts and witnesses](readings.json) · [Reader](measure.py) · [Candidate comparison](../species/README.md)

For release `20261203-electric-seams-v1`, run `level202-r7904`, SHA-256 of the manifest `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`, every reporting owner contributes one settled sharp charge in thirds of e. The counts at −3, 0, +1 are 26,779,792, 26,769,644 and 40,172,245. Use internal enrolled contacts once, lower offset first. For three readings take a centre and two distinct internal enrolled neighbours in increasing order of the centre's gateway slots. Observers recur across comparisons. The grouping is an audit of which local records can be added. A single receiver's collection of those records would need a delivery receipt.

| Group | Comparisons | Ordered tuples | Sums | Total variation from independent sums |
| --- | ---: | ---: | ---: | ---: |
| Owner | 93,721,681 | 3 | 3 | 0 |
| Contact | 123,539,727 | 9 | 6 | 0.003587060089 |
| Two neighbours and centre | 217,133,760 | 27 | 10 | 0.004048323593 |

For each position j count how often charge q occurs, mⱼ(q). In the control draw each position independently with replacement. A tuple has weight ∏ⱼ mⱼ(qⱼ)/Nᵏ for k positions and N comparisons. Sum over tuples giving the same total. The calculation uses exact integer counts before reporting shares. This keeps the frequencies specific to each role while discarding dependence.

On contacts, +2e/3 occurs 22,700,189 times (18.37481%, independent 18.37320%). On paths, −e/3 occurs 34,196,401 times (15.74900%, independent 15.74894%). The same procedure also gives totals such as −3e. These overlapping paths are dependent. The test neither rules out correlations nor establishes any particle assignment.

With the mounted archive, Python 3.12 and a C++17 compiler, run `python3 -B measure.py --scratch "$(mktemp -d)" --verify` in this directory. The native pass checks the reciprocal contact, sharp sign and reporting mask before counting. The reader verifies the archive and compares the single-owner marginal and contact count to the [existing census](../information/README.md).
