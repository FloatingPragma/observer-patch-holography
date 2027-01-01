# One source clock selects the matched payments

**2a and 2b · OPH-15 and OW-26.** Give observer 65 three units, one at a time, and give observer 0 one. When 65 records no incoming payment, moving 0's grant from first to last changes what **33 records on its first receipt**. It now hears the label of 65. Observer 7 hears that label either way. Both clocks advance exactly once.

This same condition, zero returns at the source, is **necessary and sufficient** for the three [entropy constraints](FORWARD.md) to match between the two orders on the 54 recurrent openings. The observers can select the comparison before it happens. No path frequencies, entropy values or work tables enter the selection. The experiment also distinguishes the entropy of one path from the entropy of the books containing it.

[Exact comparison](pulse.py) · [2,268 native experiments](pulse.json.gz) · [What the three leaves can recover](RECEIVERS.md) · [A separate test of successive payments](HISTORY.md)

[One further clock interval at 0](OPENNESS.md) distinguishes the repeated joint records. [Two leaves with dates](CROSSINGS.md) can reconstruct 0 on longer payment streams.

## What 33 will hear

Use the [four-home aperture](PATHS.md#which-readings-are-shared) at Level 2, seed 2026, reversed priority, with one resident unit per home. On fresh copies install each of the 54 recurrent next-door settings directly, with empty books. Place one native label at the source $C$ and none elsewhere. This is a supplied preparation. No label is added during a run. Clear each unit before admitting another. Home 640 collects without a book. The marks below count payments received by the named observer since the start of that copy.

Take $C$ anywhere in the observed cycle $33,7,65$. Write $A,B$ for the next two leaves after it. For $C=65$ these are 33 and 7. Let $j$ be the number of grants at $C$ before the one at 0, out of three at $C$.

**Before the test**, check that 0 next pays $A$ and both $A,B$ next pay collection. The three homes need only their next destinations. This specifies eight openings per source. **After the test**, $C$ can recognize exactly this set by counting no receipts.

Here is the equivalence. If $C$ hears nothing, its three issues make a full turn, paying 0 exactly once. Observer 0 must issue at least twice. It can issue at most twice without paying $C$. Its two destinations must therefore be $A$ then $B$. Neither can pay back, since that would force a third issue at 0. Conversely these three opening conditions specify both onward payments and both collections, so no payment reaches $C$.

The previous doors point along a tree toward collection. Since 0 previously pointed at $C$, the previous door of $C$ cannot point at 0. Its next payment to 0 must be on its first or second issue. Write this ordinal as $d$. Both values occur four times. Each of $A,B$ has two possible collection doors. On these eight openings,
$$
 \begin{aligned}
 \text{receipt ticks at }(0,A,B,C)&=(1,1,1,0),\\
 \text{label at }A\text{ on tick 1}&=\mathbf1_{\{j\ge d\}},\\
 \text{label at }B\text{ on tick 1}&=1 .
 \end{aligned}
$$
Indeed 0 knows the label when paying $A$ exactly when its payment to $A$ is forwarded from $C$. Its later payment to $B$ always carries it. At 0 the receipt date of the **directly funded issue** is also $\mathbf1_{\{j\ge d\}}$. Thus $A$ can predict that local clock reading at 0 without seeing 0's book. With uniform weight on the eight openings, $j=0,1,2,3$ give label probabilities $0,1/2,1,1$. The endpoint prediction holds for any weights.

A trial contains four paths. Two are single issues by $C$, one through each collection door. With buyer 0 first the other paths are $0A$ and $C0B$, and with 0 last they are $C0A$ and $0B$. These are lists of issuing homes. For every placement of the hub grant, summing the [path scores](FORWARD.md#an-identity-for-all-51-paths) gives
$$
 (P,Q,z)=(7,3,1),\qquad f=\mathbf1_{\{j\ge d\}}.
$$
The forward count $f$, the local grant date at 0 and the label at $A$ give three readings of the same switch.

## Where the source clock criterion stops

The reader compares both endpoint orders on each recurrent opening and checks every intermediate placement. It matches signed issues to receipts by edge and ordinal, checks each carried label using the issuing home's earlier receipts and then checks the resulting paths against the proposed orders. Across positions of the grant at 0, tick totals and closing doors agree. Counts below are **per source**, out of 54 starts.

| Grants at $C$ | No return to $C$ | Of these, extra forward turn for 0 last | Some return but all three scores still match at the endpoints |
|---:|---:|---:|---:|
| 1 | 20 | 4 | 0 |
| 2 | 12 | 8 | 0 |
| 3 | 8 | 8 | 0 |
| 4 | 4 | 4 | 7 |

Three is the first positive dose at which no return always gives a change. At four, the criterion remains sufficient and loses necessity. For instance with $C=65$ and next doors 1010 in order $0,7,33,65$, the scores match despite a return, and putting 0 last **loses** one forward turn.

## A response at fixed work volume

Give equal weight to each of three sources and 54 openings. A fixed position of the grant at 0, used everywhere, gives the reference counts $3m$ per 648 paths when the carried label is omitted. Every fixed sequence of prior grants permutes the openings. Each buyer occurs equally often overall. Thus reversing the orders everywhere leaves the one-path distribution unchanged.

Start instead with 0 first and change to 0 last **only** on the 24 trials selected above. The change adds 24 forward turns and 48 signed turns. All three entropy scores are unchanged in total. The opposite change from the uniform last position gives the opposite differences. In each case use the [mixed-order work ruler](VOLUME.md#which-measurements-enter) on the same 648 payments. Each eligible change moves one issue by $A$ from buyer 0 to buyer $C$ and the reverse for $B$. The sum over the three choices of $C$ is antisymmetric. Thus the six squared ranges remain $5/9$ on spokes and $2/3$ between leaves, with work volume $1/18$. Each directed triangle reading $B_C$ goes from zero to $+8/243$ or $-8/243$.

For these **unlabelled path frequencies** the [forward identity](FORWARD.md) gives a strict maximum at balance for $H+\ln(3/2)\langle f\rangle$. The slope toward the positive arm is $-\ln(3/2)/27$ nats per path. The common ratio of the linear entropy change to the negative change in reference signed sweep is $3\sqrt3\ln(3/2)$. These directions have constant immediate returns at 0. No area has been fitted.

## Which entropy does that reading predict?

Use the same 162 starts. For a common reference for the **labelled** tests, choose 0 first or last with equal probabilities on every start. Hold this choice fair outside the 24 selected trials. On those trials let $\alpha$ be the probability that 0 goes last. It is also $A$'s probability of hearing the source on tick one, conditional on selection. Relative to the fair reference
$$
 \Delta\langle f\rangle=(\alpha-1/2)/27.
$$
The forward average is per path, pooling four per trial. The following table compares readings at the same preparation. A labelled path keeps the payload of every issue on that path. Its first grant need not be at the source. The source name, when supplied, identifies the experiment's $C$ even on a path bought by 0.

| Outcome being counted | Reference bins | Ratio of added to removed reference products in one selected switch | Entropy slope in $\alpha$ at $1/2$ |
|---|---:|---:|---:|
| One numbered path | 51 | $3/2$ | $-\ln(3/2)/27$ |
| Same path and carried labels | 99 | $9/4$ | $-2\ln(3/2)/27$ |
| Same labelled path and source name | 141 | $3/2$ | $-\ln(3/2)/27$ |
| Complete tuple of four signed books per trial | 276 | $1$ | $0$ |

**Proof.** Count both endpoint orders once per start. In the first line the forward three-issue path has reference count 18 and the backward path 12. The two-issue counts agree. In the second line the two-issue path changes from unlabelled to labelled, with counts 12 and 18 respectively. In the third line those two counts are both 6 after retaining $C$. The three-issue counts remain 18 and 12 in each comparison. The last line replaces one unique tuple by another unique tuple. The reader checks each product separately at every selected start.

Thus in each of the first three lines with product ratio $r$, distribution $p$ and fair reference $q$,
$$
 \Delta H+(\ln r)\,\Delta\langle f\rangle=-D_{\rm KL}(p\Vert q).
$$
In the last line $\Delta H=-D_{\rm KL}(p\Vert q)$. More explicitly, for the four books $W$,
$$
 \Delta H(W)=\frac{24}{162}\left[-\alpha\ln\alpha-(1-\alpha)\ln(1-\alpha)-\ln2\right].
$$
The statements follow by pairing changed probabilities with $\ln q$. The full books already have zero slope, even though $A$'s response is nonzero.

The source of the difference is measurable. Order the four grant roots by buyer and then by local ordinal. Choose an independent uniform index $I$ among them. Any of the first three records $X$ is a function of $(W,I)$, since the three directly funded issues identify $C$. Thus
$$
 H(W)+\ln4=H(X)+H(W,I\mid X).
$$
At the fair reference the change of conditional entropy cancels the entire first-order change in the selected path's entropy. Counting all four books as the entropy and adding a nonzero multiple of the forward reading cannot give stationarity on this two-sided comparison. A boundary argument must specify which records the observers retain.

Run `python3 -IBS pulse.py` here to read the original signed books. Run `python3 -IB pulse.py --acquire` in the reference environment to reproduce them. The apparatus supplies the initial label, doors, buyer choices, trial boundaries and pooling weights. The receipt, onward label, timing, score identities and range comparisons follow on those preparations. This establishes a source-dependent prediction for independent local records at fixed work volume. A physical gravity result still requires identifying the relevant boundary and entropy, fixing proper volume and connecting a measured source to an independent gravitational reading.
