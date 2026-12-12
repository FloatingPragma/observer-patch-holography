# Would one yes-or-no question at each address fit?

**There is a sharp limit even when the observer chooses which question
to keep.** On the independent preparation given observer 0's recorded
journal, a single isolated memory at the proposed quarter area can
keep a vacancy answer for 99.42107694% of all owners, rounding the
count down. At 99.42107695%, rounding up, even the cheapest collection
of individual yes-or-no questions cannot be kept perfectly. Over
99.7% are reachable under the same conditions. The exception probability
for these joint statements is below 2 × 10⁻¹⁰⁰.

The two percentages bracket a coding threshold for a specified memory
and free information. They are **not** a measured size of the horizon.
The precision is for the nominal P★ = 1.6309682414. The threshold would
move with the area calibration.

[Design](DESIGN.md) · [Counts](record.json) · [Reader](read.py)
· [Exhaustive small checks](test_binary.py) · [Finite averaging](Questions.lean)

## The question that costs least

Use observer 0's [first reports](../../../late_query/README.md). At
update 2, offsets 1597150785 and 1597151107 both arrive through inlet
0. The answers to “was the initial load two?” are yes and no. Swapping
these labels changes both answers while preserving the count table.
The supplier and receiver can compare the recorded labels. A later
observer who knows only the group totals cannot resolve the swap.

Group addresses by arrival version and supplying inlet. Publish the
counts of zero, one and two in each group. Compare all orders within
each group, equally weighted and independent across groups. Before
keeping a memory, use the public information to choose a subset of
addresses. For each chosen address name any nonconstant Boolean
function of its own original load. This is a test for one label j
or its complement. The choices can differ by address. Hold them
fixed across ordered words of this class. The decoder is given the
question and address after storage. There is no access to the source,
key, or any other record of the order.

Here is a sharp bound on the joint entropy of these answers in nats.
Fix one group with n entries and counts n₀, n₁, n₂. Let Xᵢ be the
true load and Yᵢ the answer at position i, constant at unchosen
positions. In every order the chain rule gives

    H(Y) = Σ H(Yᵢ | preceding answers)
         ≥ Σ H(Yᵢ | preceding loads).

Average this inequality over n cyclic shifts of the order. Each i
occupies each rank once. For a fixed test of label j, the conditional
entropy at a rank depends only on the rank and j by exchangeability.
Add those costs over all ranks. This equals the entropy of testing
j everywhere. In fact, knowing all previous loads gives the same
next success probability as knowing just how many j entries have
appeared. The positions of j are a uniform subset of size nⱼ. Thus

    H(Y) ≥ (1/n) Σ over selected i of log binom(n,nⱼ₍ᵢ₎).

A complement has exactly the same cost. For each j both nⱼ and n−nⱼ
are at least the smallest of the three counts, so the rarest label
minimizes this binomial. **With every position selected, asking for
that same label everywhere attains equality.** The success positions
can be stored as the index of that subset. Combine group indices by
successive multiplication by the next group’s number of possibilities
and addition of its index. Decoding uses division and remainder.
This also minimizes the number of possible answer lists since entropy
never exceeds its logarithm. If questions must actually vary on the
group's support, choose the least frequent present label on each
mixed group. A uniform group has no uncertainty.

[Lean](Questions.lean) checks cyclic averaging given the conditional
inequality and the sum for a single label. The [tests](test_binary.py)
check all inventories and questions including omissions through six
positions, up to position permutations and answer complements. They
compare integer products after exponentiating and clearing denominators.

## The short list and a control

For Level 202 release `20261203-electric-seams-v1` at radius 7,904,
manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`,
the [archived table](../../../late_query/arrival.npz) has 91,149,109
remote addresses and 23,712 groups, 23,696 of them mixed. Use those
counts in the permutation comparison. For this control only, give
the memory 0.40774206035 nats per **recorded remote address**.

| Question | Log possibilities per address | Fits this control |
| --- | ---: | --- |
| Vacancy everywhere | 0.4088827088 | No |
| Single everywhere | 0.5970583773 | No |
| Double everywhere | 0.4090616305 | No |
| Rarest in each group | 0.4035160628 | Yes |
| Rarest present in each mixed group | 0.4035171919 | Yes |

The reader sums integer enclosures for the logarithms of factorials.
Each increment uses a 30-digit rounded logarithm truncated at 18
decimal places with an allowance of two last units. The output
bounds agree to the displayed places. Group choice can change which
side of the line a short list falls on. The table measures counts.
The uniform permutations and this reduced budget are controls.
The actual prefix fits easily inside the full proposed area.

## Why changing questions cannot save the full list

Take N = 20·4²⁰² and the [conditional reach theorem](../README.md).
Hold fixed just the specified journal through 7,904 before drawing
the independent exterior. Its joint exception bound is 10⁻¹⁰⁰. Reveal
the graph, interior loads, arrival versions and inlets. On the good
graphs the m exterior addresses that will reach observer 0 number
more than 0.997 N. Before publishing the tables their loads are
independent with probabilities (1,5,1)/7.

For a common comparison of the upper and lower limits order addresses
by version, inlet and then native key. Mark a cut after the first
k₀ = floor(0.9942107694 N) exterior entries. Give both decoders
the load totals per group, splitting the one group straddling the
cut if necessary. The cut depends only on the graph. The diameter D
in the reach proof gives at most G = 3D + 1 groups. Conditioned on
these counts the words are exactly the uniform permutations above.
The extra split permits exact recovery on each qualifying table.

Write q = 1/7, δ = 10⁻¹³ and h for binary entropy in nats. Bound the
aggregate shortfall of rare counts by

    Δ = Σ groups max(0, n q − minⱼ nⱼ).

This is the maximum of at most 4^G sums, choosing in each group one
of three tests or no term. Each fixed sum has nonpositive expectation
and changes by at most one under a single load change. Thus
Pr(Δ > δm) ≤ 4^G exp(−2mδ²) < exp(−400). This bound applies before
choosing which questions to retain, simultaneously for all menus.

For l the smallest count in a group, log binom(n,l) is at least
n h(l/n) − log(n+1). Indeed, with success probability l/n the l term
is maximal in the binomial distribution and hence at least 1/(n+1).
On [0,q] use the chord from zero to h(q). On [q,1/3] use monotonicity.
For **any** selection of k questions the cyclic inequality therefore gives

    H(Y) ≥ h(q) [k − 7Δ] − G log(N+1).

At k ≥ 0.9942107695 N this exceeds S★ = 0.40774206035 N by more than
3 × 10⁻¹¹ N nats. Even one later question with guaranteed correctness
requires log dimension at least H(Y), by the
[quantum memory proof](../../../late_query/README.md). For k = m,
H(Y) exceeds 0.40888596 N. The same proof gives H(Y) − S★ ≤ m h(e)
for mean error e on a uniformly chosen question and word. Hence
**e > 0.000113** for this binary task.

Conversely test vacancy on just the first k₀ addresses. Their count b
is known from the split tables. Except with probability
exp(−2k₀δ²) or less, b/k₀ ≤ q + δ. The whole set of yes positions
then costs at most log binom(k₀,b) ≤ k₀ h(q + δ) < S★. This works
for every ordering on such a table. The [rational bounds](read.py)
check both margins and the total risk. Removing the split leaves
the lower bound valid. The exact upper construction uses the cut count.

## What the test can falsify

An observer who can retrieve a nontrivial local load fact at **every**
reached exterior address from one isolated memory, on all the indicated
orders, cannot have that memory limited to S★. This is stronger than a
test requiring the full load. It still allows a shorter accessible
list, further communication, restricted preparations, a known seed,
or questions about collective properties alone. The law specifies
the journal. It does not assign this isolated memory to the effective
cosmological horizon. The [physical area premise](../../../static_cap/README.md)
is open. No conclusion here fixes a vacuum rate.

From the research repository root run the following commands. Add
`--mounted` and the observations directory to the first Python command
to recheck the compressed journal and both witness addresses.

~~~sh
d=model/candidate_laws/reciprocal_seam/openwave/row_28/sealed_loads/frontier/binary
m=model.candidate_laws.reciprocal_seam.openwave.row_28.sealed_loads.frontier.binary
.venv/bin/python -B -m "$m.read" | diff - "$d/record.json"
.venv/bin/python -B -m pytest -q -W error -o consider_namespace_packages=true -p no:cacheprovider "$d"
(cd Lean && lake env lean -j1 -DwarningAsError=true "../$d/Questions.lean")
~~~
