# Can any local reader identify the launch?

**Janus Scatter · alternating control · 2a.** Give one home all its published words and all words directly received from its three neighbours through coverage, including individual pulses and routes. Tell it the incoming contact of an isolated launch. Can it distinguish two equally likely initial tags? On the 80-home chart the answer falls into three classes. This is a calculation on the law under independent ideal draws. The final law remains open.

[Enumeration](visibility.py) · [Independent check](test_visibility.py) · [Measurements on two rings](PASSAGE.md)

| First incoming address | Rotated copies including itself | Exact from a pulse | Distinct distributions, weak signal | Identical distributions |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 60 | 40 | 27 | 13 |
| 1 | 60 | 35 | 24 | 21 |
| 2 | 60 | 40 | 28 | 12 |
| 9 | 60 | 44 | 28 | 8 |
| All launch and reader pairs | | 9,540 | 6,420 | 3,240 |

For every weak case, the best possible probability of a correct answer is **less than 0.500371 on one release**. Even with 1,024 independent repetitions of the same unknown preparation the bound is 0.511872. The near equality to chance concerns the whole direct record. It is independent of the choice of estimator.

With forwarded openings **every** home eventually receives the initial tag. The question here is whether the later service itself conveys its influence to an observer who sets those copies aside. The observer has no random seed, private draw tape, or unreported readings. The deterministic bookings in the [experiment](PASSAGE.md) are replays. The bounds make no claim against recognizing a known list of seeds.

## Which words are available?

Write $S$ for the home and its three neighbours. The reader has exactly the publications of $S$ at entries 0 through 11. Each neighbour's last publication arrives on receipt 12. Receipt 12 produces no new publication. The contact chart is supplied. Entries give the order of reports, with no conversion to elapsed time.

If a member of $S$ sends an occupied output, the pulse product locates it. The [tag rule](COST.md) gives the tag there, including on the opening, and its sign reverses at each transfer. If just one proposed launch sends such a word there, its presence or absence decides. If both do, the tags are opposite. This gives the first class. In particular a contact that first receives an occupied input on receipt 12 need not have sent any occupied word.

For every other reader, the entire set $S$ publishes only unoccupied outputs in both cases. The first turn at each such author is positive. All its first masks are independent fair signs and the second masks follow from them. They have the same joint law in both cases. Outside $S$, the first turn is negative only at the first receiving home. From entry 2 onward each turn is positive with probability $3/4$ if the preceding receipt had the occupied input and $1/4$ otherwise. These turn choices are independent given the launch, as shown [for this service](DIRECTIONS.md#what-reaches-the-reader).

## What information can come back?

Condition on the exterior turns and the masks in $S$. This conditioning is a proof device. The home never receives the exterior turns. A direction arriving on one slot goes through two comparisons and leaves on a single slot. The turns permute the slots. The signed opening directions are independent and uniform even at the chosen launch, since the opening request is uniform. Given a signed reply $j$ and its mask, the two possible request orientations are equally likely for a fresh comparison. They give the same conditional law under both launches. This follows by reversing the request and its probe together in the [comparison](../repair/walk.py). The remaining pulse is fixed by the mask and verdict.

The kernel from a signed input $p$ to the next signed direction $j$ is
$$
K(j\mid p)=(1+p\cdot j)/12.
$$
The twelve directions have zero mean and second moment $I/3$. Summing over the intermediate directions gives
$K^n(j\mid p)=(1+3^{1-n}p\cdot j)/12$ for $n\ge1$.
Follow a first reply in $S$ backwards to the most recent publication in $S$ along that path. If there is none, this is a uniform input. If the trip has $L$ links, its last observed direction $p$ went through $L-1$ exterior authors and one more comparison at re-entry. The new first reply has kernel
$$
K_t(j\mid p)=(1+t p\cdot j)/12,\qquad t=9^{1-L}.
$$
The later second reply, given that first reply, has the same law under both preparations. With fixed routes, paths never split or merge. Unobserved parts of distinct returning paths use disjoint fresh draws, even where the authors coincide. Hence these conditional kernels generate the joint record in publication order. A transfer within $S$ has $L=1$ and is common.

## Two tests for equality

Couple the two exterior turn histories by using one common uniform at each home and entry. Retain the same masks in $S$. For a particular first return through the exterior, let $a,b$ be its probabilities under the two hypotheses. Multiply the smaller of the two required turn probabilities at each step to obtain $c$, the probability of this same trip under both. The first turn, when present, is deterministic. If all trips have $a=b=c$, both histories give the same conditional reader law. The enumeration finds 3,240 such pairs.

Conversely, group the trips by departure entry, length and directed first and last contacts. Take a shortest length for which the sum of $a-b$ in a group is nonzero. Any path with additional visits to $S$ contributes equally in both cases, since it is a concatenation of shorter transfers whose summed probabilities agree. Turns at different entries are independent. Compare the signed departure direction to the first reply at re-entry. At departure all slots are independently uniform given the turns. A path from another slot contributes zero. The difference in the two dot product means is therefore the nonzero sum divided by $3^{2L-1}$. Every remaining case has such a witness. This criterion does not assume that failure to find a difference proves equality.

The independent calculation propagates all 240 inputs with integer weights through the whole chart, allowing intervening visits to $S$. It uses the service's own simultaneous sign operation. It verifies every distinguishing moment and checks directly that no path between observed slots in the equal cases can encounter a turn whose probability changes. The four orbits use rotations preserving the cyclic order. They cover all 240 starts. The chart and both tag choices transform together.

## Upper bound for the weak cases

Use the coupled turns to define a common comparison distribution $Q$. For a re-entry with the same backwards trip in both histories, keep the exact conditional kernel. When the trips differ, use a fresh uniform first reply. Keep the usual within-home operations. This is only a comparison distribution for the proof. It need never be simulated or supplied to the reader.

For a trip present on one side alone, the divergence in natural units from a uniform reply is independent of $p$. With $f(x)=((1+x)\ln(1+x)+(1-x)\ln(1-x))/2$, the two axial and ten oblique directions give
$$
D(K_t\Vert U)=[f(t)+5f(t/\sqrt 5)]/6
\ \le\ t^2/[6(1-t^2)] .
$$
Here $L>1$. The inequality follows from $f(0)=f'(0)=0$ and $f''(x)=1/(1-x^2)$. A path with no previous observed direction has zero cost. Apply the chain rule with the coupled turns disclosed and then forget them. The two divergences from $Q$ are bounded by
$$
D_-\le A=\sum\frac{a-c}{6(81^{L-1}-1)},\qquad
D_+\le B=\sum\frac{b-c}{6(81^{L-1}-1)} .
$$
Sum over all exterior first returns with their start entries. A return appears once, at its final first reply. When the coupled trips agree no cost is charged. With $n$ independent repetitions, the triangle inequality for total variation and Pinsker's inequality give
$$
P_{\rm correct}\le \tfrac12+\sqrt{n/8}\,(\sqrt A+\sqrt B).
$$
The [tests](test_visibility.py) check the stated bound by rational arithmetic for every weak case. For address 0 the excess above chance at homes 19 and 20 is at most 0.000277 and 0.000212 respectively on one release.

## What this constrains

This service transmits a prepared sign over nine links. Its local angular response away from every published sign is strongly limited by two independent comparisons per intervening home. Changing the estimator at those same homes cannot restore reliable identification in a modest number of releases. A repair that keeps the same isolated path, turn law, independent comparison kernels and observation cut inherits this obstruction. Additional shared records, a different dependence between comparisons or more than one occupied input can change it. None of these bounds identifies a particle, a clock rate or a geometry.
