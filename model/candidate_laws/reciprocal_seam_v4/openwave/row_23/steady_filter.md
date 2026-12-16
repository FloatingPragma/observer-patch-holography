# One charged receiver can weigh a moving launch

Receiver **1374951090** can recover the conserved exchange Q on **any**
three-upper launch of the six neutral holders, including coherent ones.
It needs neither a second charge nor an end sign. Randomize the wait
before attaching the visitor. The shortest wait window that gives the
exact steady means of all these home bits extends to **100 neutral
sweeps**, even if signed weights were allowed.

[Age tickets and home rates](steady_filter.json) ·
[Integer construction](steady_filter.py) · [Tests](test_steady_filter.py)

## 2a · What the receiver records

Use [entry 1544](../row_26/probe_guide.py), site 3, plus one charge in
thirds, on the [same registered lines](visitor_clock.md). Simulated
follow-up on Level 202 r13952, release `20261203-electric-seams-v1`,
seed 2026120202, manifest SHA-256
`da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`.

* Start just before B. On each fresh copy independently draw age j.
  Read the integer tickets at ages 0…50, reflect about 50 without
  repeating the middle and divide by their sum. The mean is 50.
  The holders count j untouched sweeps, B followed by A,
  two continuing records each per sequence including waits.
* Attach the visitor with the registered exterior and start the same
  charged comparison at every age. On a fresh copy per stop record
  home or away at spoke visit 2, 3, …, 20. No earlier measurements.
  Pool all trials for each stop. Prepend 1 to the probabilities and
  use the [stationary reader](../row_26/probe_rank.py) for this site.
  Retaining the visitor up to the requested stop is essential.
  More neutral prefixes alone cannot rescue the second-visit test.
* Extending to 32 lowers the [reader's](../row_26/probe_rank.json)
  absolute probability gain from at most 21374 to at most 176.
  Predict the pooled home rate at visit 33 with gain at most 7.

| Launch | Q, no wait using 32 | Q, uniform 0…100 | Ticket Q, 20 or 32 | Predicted and held 33 |
|---|---:|---:|---:|---:|
| 004044 | 3.028225 | 3.998868 | 4 | .195072293 |
| 040404 | 5.653035 | 6.011532 | 6 | .194031845 |

The first two columns deliberately apply the stationary reader outside
its calibration. For rate error ε and age-law error δ in total variation,
allow 176(ε+δ)+10⁻⁸ for the longer Q and 8(ε+δ)+10⁻⁸ for the visit-33
check including its own measurement. This assumes the calibrated
preparation, clock counts and receiver. The lottery itself never
amplifies a uniform error in an individual home frequency.

## 1 · Exact filter and minimum window

Write F=AB and D(O)=F†OF on the twenty words. Each home effect is a
linear combination of neutral permutations. In a path expansion, fix
the charged position history. Electric prices and charged swap amplitudes
depend only on that history since 0 and 4 have equal charge. The other
turns are sums of permutations. Returning the visitor home leaves six
permuted letters, and taking the squared norm still gives permutation
effects. So these effects commute with Z, the sum of I−Swap over all
fifteen pairs.

This specializes the [240-sweep colour filter](../row_26/steady_source.md)
to the binary stock. Integer spectral projectors up to scale give Z
eigenvalues 0,6,10,12 of ranks 1,5,9,5. In each block the j-th power sum
of the eigenvalues of 1024D equals |tr((32F)ʲ)|² within that block.
Newton's identities therefore give exact polynomials without estimating
phases. Undo the scaling, remove repeated factors and the root 1.
The degrees are 0,12,72,16. Their least common multiple g has degree
100 and **every coefficient is positive**. Those are the tickets.
Since D is unitary, g(D)/g(1) projects every Z-commuting effect to
its exact steady part. This equals its infinite Cesàro mean, including
any surviving degeneracy. Thus the pooled rates equal the rates on
a sweep-stationary preparation. [Q](neutral_balance.md) commutes
with both F and Z, so the stationary reading gives the original Q.

Already for the single second-visit home effect O the Gram matrix of
O,D(O),…,D¹⁰⁰(O) has determinant between 10⁻²⁷⁷ and 10⁻²⁷⁵ by
1024-bit interval arithmetic. Entry i,j is `tr(O D^|i−j|(O))`.
A polynomial f yielding a steady effect obeys (D−1)f(D)O=0.
The Gram certificate excludes degree below 100. At degree 100,
subtract a multiple of g cancelling the leading term to see uniqueness
after normalization. A common shift of all ages preserves this argument.
This minimum concerns exact steady home means for all launches, not
an optimized direct inference of Q, approximate means or sample cost.

**2b.** The neutral wait and the visitor visits are separate local
appointments. Their conversion to a common proper time or gravitational
source remains open.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_23.steady_filter` from RER.
