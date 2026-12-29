# Janus Exchange

**Archived on 29 December 2026.** [Level-indexed repair](../../candidate_laws/level_indexed_repair/README.md) is the OPH reference repair law. The results below belong to this experiment on Janus and its stored spheres. See [the archive](../README.md#janus-and-its-experiments).

**Can one home change another home's next answer after release?** Yes, on a common axis. In one run the only negative answer moves from 0 to 5 to 9 to 15. Each new author makes a fresh comparison. Change the question repeatedly and even a reader with all the first signs can lose almost all ability to identify the preparation.

This is an experimental variant of [Janus](../janus/README.md), the reference candidate for the repair law. The final law has yet to be found.

[Plan](PLAN.md) · [Rule](law.py) · [Independent replay](audit.py) · [Who can see the signal?](READERS.md) · [Scorecard](SCORECARD.md)

## 1 · What crosses a contact

In the [original rule](../janus/network.py) a home answers three questions from its own preceding answers. At fixed requests and probes an induction at each other author excludes any change in its answers when only home 0's opening changes. Its receipts can change. Indeed observer 1 can answer twice before 0 answers once. Reversing just a request with the probe held fixed also fails to change the retained direction. Both the request and its decision reverse. The [checks](test_exchange.py) cover the opening change at seed 321 and all 1,728 direction triples for request reversal.

Keep the [native Janus comparison](../janus/law.py). On each question a home selects one of its three contacts uniformly. The contact asks for direction $q$. The home compares the previous signed answer $p$ and the request to one private pole $u$. It sends the signs $x$ and $y$ of those two dot products. The contact sends back $w=xy$. The ordinary retained direction is $wq$. The selected address goes in a public envelope with the page. Peer and pole draws use separate streams indexed by the seed, home and local count. The question menu is supplied. No route is supplied.

**One change to retention.** When two homes select each other and their signed answers are opposite, each uses the other's $x$ with its own $y$ for its next input. The written page stays intact. If the first signs differ, both directions reverse, exchanging the two answers. In every other case the two directions stay put. Mutual choices are disjoint.

The pole probabilities are the Janus weights proportional to $|q\cdot u|$ on the twelve directions. Summing them over each pair of signs gives

$$
\Pr(x,w\mid p,q)=\frac{1+w\,p\cdot q}{4}.
$$

[Test the coefficients](test_exchange.py) of $1$ and $\sqrt5$ separately in all 144 settings. Conditional on the decisions the first signs remain independent fair signs at this comparison. The transfer therefore divides the two possible assignments evenly. This uniquely maximizes binary entropy over assignments of an opposite pair. It presupposes the pole weights and the choice of allowed assignments. It does not derive those choices, settle A3 on full journals or give the full quantum event algebra. A classical reset also fits these readings.

## 1 and 2b · What each observer keeps

Use complete native screens with 20 or 80 homes. The first reply at a home is page zero. To write page $r>0$ the home waits for page $r-1$ from all three neighbours. It records those replies and relays their newest first pages through the native contacts, adding each new origin once. The proposal and retention test use only the preceding local reply and the matching neighbour reply. At full coverage receive the last three replies once and stop, without another question. The supplied [modular hand](../janus/network.py) labels each entry by its exponent, including the final receipt.

The first delivery from an origin at contact distance $r$ comes at version $r$. Induct along a shortest path for arrival, and observe that a first page can cross at most one contact per version. The first pages form exact balls from zero. All homes on each tested screen have equal eccentricity $D$, respectively 5 or 11. Thus each writes $D+1$ answers and a receipt. A home of minimal unfinished count can advance. Every commitment consumes one of finitely many slots. Earlier dependencies and indexed choices fix each page by induction, so all ready orders agree. The records give the same order of these dependencies to observers who can compare them. This claim concerns the page dependencies, with no total order between unrelated events.

[Replay](audit.py) uses the same indexed choices and contact table. It computes the projections from port adjacency, exchanges directions in disjoint pairs, and checks every reply, receipt, hand count and first shell against graph distances. It shares the tape and atlas. [Tests](test_exchange.py) also compare low, high and random ready orders and corrupt records. The test domain ends at these two screens. In particular, differing coverage radii would require a separate stop rule.

## 2a · Fresh measurements after release

Prepare all homes along the request except for one opposite opening. Keep the question fixed. An aligned question repeats the input sign with certainty. At every version the new decisions are a permutation of the preceding decisions. Exactly one is negative. Its home changes without a new setting or an extra transfer coin. For the contact matrix $A$, the single negative has transition law

$$
K=\frac{15I+A}{18}.
$$

A particular contact needs reciprocal selection with probability $1/9$ and a first-sign mismatch with probability $1/2$. The draws are fresh, so the first move has probability $(5/6)^{r-1}/6$ at $r\ge1$, with probability $(5/6)^D$ of no move. Return at two, including two stays, has probability $(5/6)^2+3/18^2=19/27$.

[All traces and controls](release.json) · [Detector](release.py)

| Homes | Source, question | Runs | Moves / opportunities | Never moved | At source at two | Reached distance at least two |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| 20 | 0, 0 | 64 | 52 / 320 | 27 | 44 | 7 |
| 80 | 0, 0 | 64 | 113 / 704 | 11 | 45 | 26 |
| 20 | 7, 2 | 16 | 13 / 80 | 8 | 10 | 2 |
| 80 | 7, 2 | 16 | 32 / 176 | 2 | 14 | 9 |

The first two runs at home 0 include replay development. Seeds recur across sizes and controls. In the first example above, Level 0 seed 14182001 gives 0, 5, 9, 15, 15, 15. The preceding pair of pages predicts all 78,400 next decisions across the table. The other reader at the previous peer receives each new page one entry later. These identities follow from the update, so the pages in a book do not count as separate independent trials.

In 16 paired controls at each size the negative moved in 8 and 13 runs. Keeping the local first sign stopped every move. Ordinary preparations produced no negatives. Two adjacent reversals retained two negative decisions. At 4 and 9 mutual encounters, exchanging identical signs is invisible. The recorded motion alone gives no individual identity through an encounter. Changing the detector to a neighbouring direction at version one broke the single-negative description in all 32 controls. [A distributional prediction survives](READERS.md).

## 2b · A second way to estimate the local count

Observer 0 can estimate an unknown comparison count from the fraction of independent releases with a negative answer there. The probability is $(K^r)_{00}$. Symmetry and degree three place the eigenvalues in $[2/3,1]$. Connectivity gives just one constant mode and the vector at 0 has nonzero weight outside it. Thus the return probability is a strictly decreasing sum of positive powers with limit $1/N$ for the continued kernel. The finite books test only their recorded counts.

[Masked counts](discrimination.json) · [Exact binomial calculation](discrimination.py)

| Local count withheld | Negative at 0 / 256 | Best count | Compatible counts |
| ---: | ---: | ---: | --- |
| 1 | 219 | 1 | 1 |
| 2 | 176 | 2 | 2 |
| 3 | 157 | 3 | 3 |
| 4 | 130 | 4 | 4, 5 |
| 5 | 114 | 5 | 4, 5 |

Each estimate receives one count from the Level 0 trials starting at 14184100, with the five possible return rates. It maximizes the binomial likelihood. Keep a count if both inclusive tail probabilities exceed 0.005. The union bound gives at least 95% simultaneous coverage under independent releases, allowing reuse of books across the five columns. Always staying predicts 256 in every column.

This tests how many exchanges have occurred using responses alone. The rates come from the same law. Changing the duration assigned to every wait while preserving the page dependencies leaves the entire experiment unchanged. So does changing the speed of the supplied hand relative to an external unit if only the count is read. A second physical clock, a separation of dwell from flight and a proper-time calibration remain open. No mass follows from a decay rate of this matrix.

## Replay

Run from the OPH root with the model test environment and assertions enabled.

```sh
python -B -m pytest -q -W error --confcutdir=model/archived_laws model/archived_laws/janus_exchange
```

For individual receipts run `python -B -m model.candidate_laws.janus_exchange.release`, replacing `release` by `oblique`, `readers` or `discrimination` as needed. Each command runs the complete experimental law in OPH. The measurements belong to this variant alone. The receipts give the native atlas SHA-256, preparation seeds and hashes of the settled journals in run order. Each journal set contributes the raw bytes of the SHA-256 of its tuple representation. [Control order](release.py) includes the null, release, disabled exchange, tilt and pair. These are fresh simulations. No Collider archive or simulator trace is used as an observer's evidence.
