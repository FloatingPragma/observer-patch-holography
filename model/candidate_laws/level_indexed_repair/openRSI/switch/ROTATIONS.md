# What two consecutive readings force on the eight-position clock

**2a and 2b · Level-indexed repair v0.1.** P compares two readings at the same position in successive blocks of the [one-unit experiment][one]. The signs agree **twice in eight** on every opening. Start the second reading one contact later and half the tables give **six in eight**. Both individual frequencies survive this change.

The two readings raise the minimum quantum memory from three dimensions to **five**. If mixtures with the same predictions must have the same matrix, the minimum rises from four to **eight**. In that case the measured signs have a common classical description in every exact fit. Both results give a further test four payments apart.

## Match the records

Use the [ten stations][tree] on Level 2 and the bounded Level 202 patch. Unused doors pay a collector. Use both orientations with default priority. P is 0, H is 33 or 3, and H's branches C and D start at slots 96 and 38 or 8 and 10, respectively. Each buyer starts with 1,024 extra units. For lead $d=-3,\ldots,4$, place $|d|$ extra near C if positive or near D if negative. Give one unit near C every 64 exchanges, eight times.

P numbers direct receipts from H. H pays P, C and D once each per triple. Match those three receipts by ordinal. In block $k=0,\ldots,8$ use $i=64k+j$ for $j=16,21,\ldots,51$. Give each start equal weight. Use the same $j$ across blocks. These are exact frequencies on a single release for each preparation and apparatus.

* P subtracts H's credit at receipt $i$ from its value at $i+4$. Give $X_k=+1$ for a difference of 6 or 8 and $-1$ for 7.
* In groups $i$ through $i+3$, H counts each branch separately. One reply gives $-1$, two give $+1$. Call the signs $c_k,b_k$ for C and D. D checks $b_k$ by counting its own issues to H between receipts $i$ and $i+4$ from H.
* H receives four payments from P plus the branch counts. Hence $X_k=c_k b_k$. D's sign and P's sign recover C's sign and the credit difference $7+(c_k+b_k)/2$.

## Predict a pair

Request $(X_k,X_{k+1})$ for any $k=0,\ldots,7$. Hide the start, other entries and opening label. By the [branch calculation][words], C advances one position per grant and D stays fixed at matched starts. Either branch sign agrees with its one-position shift twice in eight. So $X_k=X_{k+1}$ twice in eight. This prediction uses the separate branch rotations. Single frequencies alone leave the pairing open.

Write $r=d+k$ modulo eight. The [single counts][one] for positive signs are $M(r)$ and $M(r+1)$ with $M=(8,2,4,6,0,6,4,2)$. These margins and six disagreements fix all four cells. In particular

$$
\Pr(++\mid d,k)=\frac{M(r)+M(r+1)-6}{16}
=\frac14\,\mathbf 1_{r\in S},\qquad S=\{0,2,5,7\}.
$$

The [replay](rotations.py) checks all 256 tables in the 32 [archived releases][data]. Moving just the second start one contact later gives six equal pairs for $r=1,2,5,6$ and two otherwise.

## Exact memory costs

All information about $d$ passes through the memory. Mix preparations affinely. Allow a different detector at each $k$. A quantum model uses density matrices and positive effects summing to the identity. A classical model uses probability distributions over labels. Detectors may randomize. These bounds also hold with one transformation repeated $k$ times and one fixed detector reporting the pair together. There is no feedback between the two readings in this test.

| Requested signs | Quantum | Quantum identifying equivalent mixtures | Classical |
|---|---:|---:|---:|
| [One][size] | 3 | 4 | 8 with mixture identification |
| Two successive signs | 5 | 8 | 8 even without mixture identification |

**Lower bounds from the event $++$.** Permute rows by $d=5a$ and columns by $k=-5b$ modulo eight. The positive entries are exactly $a-b=0,1,2,3$ modulo eight.

* The first five rows and columns give a lower triangular table with positive diagonal. Each successive preparation adds a dimension. Its diagonal effect annihilates all earlier supports and has positive probability on this one.
* All eight diagonal entries require different classical labels. A label contributing to two would make both crossed entries positive, which the table forbids.

**Attainment.** Choose label $t$ uniformly from the four positions with $d+t\in S$. Report $X_k=+1$ exactly when $t-k\in S$. There is a unique $++$ at $k=t$. Counting gives the two margins above. Moving $t$ to $t-1$ implements one step.

For a quantum encoding use unit vectors $v_d=\frac12\sum_{d+t\in S}e_t$ in eight coordinates. Their span has dimension at most five because each $v_d+v_{d+4}$ is the same vector. The coordinate shift preserves the span. Compress the coordinate measurement to it and use the same report rule. Squared coordinates give the required weights. This encoding retains distinctions between mixtures invisible on this menu.

## What equality of predictions forces

The pair frequencies depend affinely on the single frequencies. Thus the pair reports preserve all mixture identities. Suppose mixtures with equal predictions have equal matrices. Then $\sigma=(\rho_d+\rho_{d+4})/2$ is independent of $d$. Work on its support. Each opposite pair is perfectly distinguished by $X_{-d}$. Its supports are complementary orthogonal subspaces, and $\sigma$ is block diagonal across that split.

Let $F_k$ be the $++$ effect. For every opposite pair it vanishes on exactly one preparation. Its range therefore lies on one specified side of every split. Distinct columns choose different sides somewhere. The eight nonzero ranges are mutually orthogonal. Although the effects come from separate detectors, $\sum_k F_k\le I$. The probabilities sum to one in $\sigma$, which has full rank here. Thus the sum equals $I$ and the effects are orthogonal projections.

These projections refine every split. Each range is the entire intersection of its specified sides since the ranges exhaust the space. Consequently $\sigma$ commutes with every $F_k$. Each preparation is twice $\sigma$ on its occupied blocks and zero elsewhere. The preparations commute. The label weights are precisely the observed $++$ probabilities, so the eight-label construction respects all mixture identities.

Even a different joint detector giving the same single frequencies must have each positive marginal equal to the projection onto the support of $\rho_{-k}$. Certainty and impossibility on the two complementary supports force this. The joint effects must lie inside the matching intersections. Hence every such joint reading follows the label rule.

## A test four payments apart

The label rule predicts $X_{k+4}=-X_k$, four grants apart. There is a second reason to test it. Even **without** mixture identification, at dimension five this prediction follows if one measurement reports the nine signs together with the given adjacent tables.

Indeed, any four consecutive rows in the permuted order span four dimensions. Apply the triangular argument to five consecutive rows starting there. Each $++$ effect annihilates four consecutive rows and therefore has rank one. Their lines are distinct by the different zero patterns. The $--$ effect at $k$ has the same zeros as $++$ at $k+4$ modulo eight, hence the same line.

Each word effect is bounded above by every pair effect it contributes to. A nonzero word effect can therefore occupy at most one $++$ line and at most one $--$ line. Each kind of repeat occurs once on average, since its probability is $1/4$ on four edges and zero elsewhere. So every word of positive probability has exactly one of each, four edges apart. All other edges alternate, forcing the prediction. This argument uses the joint record. Separate pair detectors in a five-dimensional model need not supply that record.

**A competing prediction.** Store $d$ and form $Y_r=(-1)^r X_{r-d}$ with cyclic indices. Go from $Y_0=+1$ to $Y_4=-1$ and back to $Y_8=+1$. In each half choose one of the four edges uniformly for the sign change, independently across halves. This gives the specified margins and two equal X pairs in eight at each edge. At $d+k=2$, however, $X_k$ and $X_{k+4}$ are independent fair signs.

### A separate detector reproduces the rival’s four-grant tables in five dimensions

Keep the vectors $v_d$ and every adjacent detector. Suppose P can request a separate pair four grants apart. Let $A,B$ project onto $v_{-k},v_{4-k}$ respectively. These vectors occupy complementary sets of four coordinates. Put $R=I-A-B$ on the five-dimensional span. The original positive marginal at $k$ is $A+R/2$. It accepts the first vector and rejects the second. Every vector $w$ in the range of $R$ has $w_{t+4}=-w_t$ since the coordinate sums $w_t+w_{t+4}$ are constant on the span and $w$ is orthogonal to the constant vector. The accepted coordinates select one of each opposite pair, hence half the squared norm there. Four grants later the positive marginal is $B+R/2$.

Use effects $(R/2,A,B,R/2)$ for $(++,+-,-+,--)$. This preserves **both marginal operators**. Put $p=M(d+k)/8$. The overlaps of $v_d$ with the two unit vectors are $p$ and $1-p$. The four probabilities are therefore $p(1-p),p^2,(1-p)^2,p(1-p)$. These are independent signs with the stated margins, exactly the rival’s four-grant table. This detector cannot read out a pair from the same nine-sign record as the adjacent detectors in dimension five. P can distinguish the two predictions by keeping the same start across blocks and comparing the recorded signs.

**Comparison.** For $k=0,1,2,3$ all **1,024** matched comparisons give opposite signs, including all 128 at $d+k=2$ modulo eight. The replay also checks the predicted whole words. Within each word D's sign is evenly split across its two occurrences, since shifting the origin by four flips both branch signs. Thus a detector drawing one fair sign alongside the label supplies the joint reports of D, H and P above at the same memory cost. This comparison uses existing records. The counts overlap and carry no independent sampling claim.

Run `python3 -IBS rotations.py` here. It checks the archive digests and regenerates the 32 releases with the [payment reader][reader]. The apparatus, grants and choice of sampled starts are supplied. The conclusion concerns predictive memory for those reports. The classical construction leaves a physical interference phase, a source of outcome probabilities and the conversion to elapsed time open.

[one]: ../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/two_returns/orbit/source/rails/cycle/arms/SINGLE.md
[tree]: ../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/two_returns/orbit/source/rails/cycle/arms/README.md
[words]: ../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/two_returns/orbit/source/rails/cycle/arms/COUNTS.md
[data]: ../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/two_returns/orbit/source/rails/cycle/arms/one_unit.json.gz
[size]: ../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/two_returns/orbit/source/rails/cycle/arms/SIZE.md
[reader]: ../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/two_returns/orbit/source/rails/cycle/arms/check.py
