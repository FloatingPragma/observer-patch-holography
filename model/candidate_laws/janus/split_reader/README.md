# Can the delivery pattern predict the replies?

**Janus v1.** A reader recovers the twenty groups of four homes and a twelve-way comparison table from the 80-home book. After disclosing three rows of question labels, that table predicts the sign of the mean on all twelve withheld oblique pairs. The measured contrast is 0.451. A proposed cancellation rule predicts 0.447. Equal pole weights predict 0.333.

The screen and the instrument in v1 both use icosahedral structure. This comparison checks the connection on actual records. It leaves the alignment of the two devices open. The final law remains open.

[Plan and failed calibration](PLAN.md) · [Reader](splits.py) · [Prediction](forecast.json) · [Counts](results.json) · [Integer sampler](cancel.py) · [Why cancellation works](CANCELLATION.md)

[Ordered responses and orientation](DIRECTED.md) · [Recovering the field from anonymous counts](PATCHES.md)

**What would let another home keep an earlier direction?** [Independent fresh comparisons](CONTRACTION.md) lose the signal in a circuit with at most three successors. [Seven correlated replies](REFLECTION.md) transmit an already measured label but break [equivalence of preparations](AFFINE.md) if used on an undisclosed input. For exact repeats under port rotations, [a bound and a construction](TURN.md) show that retaining a transverse response needs at least six real coordinates of future verdict probabilities. The native three-page data distinguish the proposed instrument from the v1 reset.

[Keeping one bit about the middle comparison](fringes/README.md) gives two conditional modular frequencies with irrational ratio. The repeat probabilities exclude a nonzero common rotation interval between the last two questions under the specified clock model.

## 2b · From one home to the smaller screen

Use home 0 at ready order 2, seed 1044 on 20 homes and 2012 on 80. The [tests](test_splits.py) give the full digests. Decode the contacts by matching reciprocal signed prefixes in its final collection. Ambiguous matches stop the reconstruction. A contact distance predicts the first collection containing a seal, counted from the listener's own seal at zero. Check all 400 and 6,400 such predictions against the actual histories. These indices give no elapsed times.

Which yes or no questions could add up to this distance? A question divides the homes into two nonempty parts. Give it a positive weight and charge it once whenever the answers differ. Merge repeats and identify complementary questions.

1. Both sides must contain every shortest path between their members. Crossing out and back would make the sum along the path strictly larger than the distance between its ends.
2. Every question separates some neighbours $u,v$. A home nearer $u$ must agree with $u$, since a shortest path from that home to $v$ passes through $u$. Assign ties both ways in turn and close each side under shortest paths. Discard intersections. This enumerates every possible division.
3. Set the sum crossing each contact to one. Exact elimination gives independent columns. Check the positive solution against every distance. Uniqueness concerns this class of additive questions only.

On 20 homes there are ten questions of weight one half. On 80 there are ten of weight one half and six of weight one. Take the ten answers of lower weight. Each word now occurs four times. Identify equal words. The resulting graph matches the smaller settlement up to relabelling. The half-weight contribution alone gives its exact contact distances. The six remaining answers give the entire difference between the two readings for every pair. No grouping by simulator index enters this calculation. This recovers a coarser delivery structure. An independent smaller run still has its own probes and replies.

## 2b · Two ways to recover the same three modes

Of the six-bit words, twelve occur five times apiece and twenty occur once. Write $C$ for the twelve rows in sign form. Two rows can differ in 0, 2, 4 or 6 places. Let $A$ join pairs differing in two places. Each singleton's three ordered neighbours give a triangular face. Each directed edge occurs once, and the majority signs on each face give its singleton. Renaming homes changes neither the comparison nor its spectrum.

Let $X$ indicate membership in the twelve groups, with zero rows for singletons. Write $D_r$ for the zero-one table of first appearances at collection $r$. The [two readers](test_band.py), homes 0 and 79, independently predict the following counts. The replay compares all homes' actual logs.

$$
X^\top D_2X=10I+2A,\qquad X^\top D_3X=6A,\qquad X^\top D_4X=10A .
$$

So $10I-X^\top D_2X/2$ gives the [port repair operator](../../../../Lean/Screen/PortGramRepairBand.lean) $5I-A$. The largest nonconstant eigenvalue of $X^\top D_2X/20$ is $(5+\sqrt5)/10$, with multiplicity three. Let $P$ project on that subspace. The entries of $4P$ at differences 0, 2, 4 and 6 are $1,1/\sqrt5,-1/\sqrt5,-1$ respectively.

Independently stack the six signs of **all** eighty homes in $Z$. Its column product is $80I+24S$, with $S$ symmetric, zero diagonal, signs off the diagonal and $S^2=5I$. Project the twelve rows $C$ onto the leading three modes of this product and normalize to unit diagonal. The same Gram table follows, since

$$
C(I+S/\sqrt5)C^\top=(6+2\sqrt5)\,4P .
$$

The checks compare integer coefficients in both identities. Pooling, sign coding and the choice to read the leading nonconstant modes are parts of the reader. These are three independent comparisons. They do not establish three spatial dimensions or propagation of a closed three-component field.

## 2a · Fresh questions

At one author multiply the verdicts of two successive pages. If the requests are $i,j$, the first verdict sets the sign of the next input. Its square is one, so the product compares $i$ and $j$ against the second probe. Read those products in the delivered books of 0 and 79. Count each author once. The native kernel checks the copies. All settlements in this test have 80 homes.

The [reader](blind.py) uses the unordered question pair, with no lookup of the installed poles. Rows 0, 1 and 2 in 256 releases left eight tables possible. Questions 1 and 2 were opposite. The [revised plan](PLAN.md) used 0, 1 and 4 on 256 new releases. Each two-row subset still leaves eight tables. All three rows determine a single **relation table**, although many correspondences of the twelve labels give it. Freeze this before settling the next 512 screens. The question rows use the first two pages. Scoring uses only pages two and three with both requests among 5, 6, 8, 9, 10 and 11.

* All 1,633 repeats agree. All 1,712 opposite comparisons disagree.
* For each of twelve other pairs orient the verdict product by the predicted sign. Each mean is positive. Together the 7,008 comparisons give $3160/7008=0.45091$. The simultaneous 95 percent interval for the pooled mean under the stated independent sampling assumptions is 0.40867 to 0.49316. It contains $1/\sqrt5$ and excludes $1/3$. All twelve individual intervals contain the prediction.
* Exchange labels 5 and 6. Four oblique signs stay unchanged. The mean scored on the same sample falls to $-972/7008$. A simultaneous relabelling preserving every comparison cannot be detected this way.

The [results](results.json) give each row as the two requests, predicted number of differing bits, sample count and raw signed sum. These are fixed replay observations. No measured bearing ties a particular question to a particular corner. Janus supplies its own pole distribution. The separate integer implementation tests whether the same responses can be obtained without entering the angular magnitudes. Starting from the [A1 incidence rule](CANCELLATION.md#what-this-settles), all 512 held-back journal digests agree. The reference law and scorecard remain unchanged.

## Replay

From the repository root set `KERNEL` to the [Collider kernel directory](https://github.com/muellerberndt/large-defect-collider/tree/90b2466781e78db6ae7ede7be553e1c8151d2940/docs/kernel). The replay verifies [the pinned files](../pinned.mjs). Use a temporary directory for intermediate journals.

~~~sh
d=model/candidate_laws/janus/split_reader
m=model.candidate_laws.janus.split_reader
out=$(mktemp -d)
node "$d/books.mjs" "$KERNEL" 44070000 256 > "$out/first"
node "$d/books.mjs" "$KERNEL" 44071000 256 > "$out/three"
python -m "$m.replay" freeze "$out/first" "$out/three" > "$out/forecast"
diff "$d/forecast.json" "$out/forecast"
node "$d/books.mjs" "$KERNEL" 44080000 512 > "$out/test"
python -m "$m.replay" score "$out/forecast" "$out/test" > "$out/results"
diff "$d/results.json" "$out/results"
python -m "$m.verify" "$out/test"
python -m pytest -q "$d"
~~~
