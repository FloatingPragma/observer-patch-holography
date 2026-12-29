# Janus Turn

**Archived on 29 December 2026.** [Level-indexed repair](../../candidate_laws/level_indexed_repair/README.md) is the OPH reference repair law. The results below belong to this experiment on Janus and its stored spheres. See [the archive](../README.md#janus-and-its-experiments).

Three neighbours can tell which way a home turns from fresh replies without inspecting its earlier votes. On the 80-home sphere the test distinguished each fixed turn and a fresh random choice. On 20 homes two comparisons fell short. Can late replies tell them which signal started the exchange? By the last active entry on 80 homes even pooling all fresh replies leaves [less than $2.48\times10^{-9}$ total variation](LOSS.md) from changing one opening page.

Janus Turn is an experimental relative of [Janus v1](../janus/README.md). It uses the [two comparisons with a private flag](../janus/split_reader/TURN.md#six-coordinates-suffice) and feeds their votes into the choice of partner. These readings belong to Janus Turn. The final OPH law remains open.

[Plan](PLAN.md) · [Results and book digests](results.json) · [Entropy](ENTROPY.md) · [Independent test of mixtures](MIXTURE.md) · [Scorecard](SCORECARD.md)

## 1 · What the homes do

Each home writes three opening pages, one per contact, at its own entry zero. A page gives the requested port $q$, two signs $x,y$ and their product $w$. The signed direction is $wq$. At the opening $q,w,y$ are independent and uniform. In service the home chooses $w$ by comparison, draws a fair $y$ and sends $x=yw$ and $y$. Its partner returns their product.

At entry $r>0$ the home receives the neighbours’ words from their entries $r-1$. Read the opening page addressed to this home or, later, the second reply addressed to it. For each of these three incoming directions $p_i$ in cyclic contact order make two new comparisons. Send the first reply $A_i$ to contact $i+\delta$ and the second $B_i$ to $i-\delta$ modulo three. Write the route $\delta$ and all six pages. Only the signed direction of $B_i$ feeds the next comparison at its destination.

* Initially $\delta$ is the sign of the determinant of the three incoming directions, with ports 0, 1, 4 positively oriented. Break a tie by the product of the three incoming $y$ signs.
* Each pair of signed replies $a,b$ to $p$ gives one vote, the sign of $b\cdot(a\times p)$. On a tie take the $y$ sign of the second page. For the next entry take the majority of the three local votes.

Start each pair at $p$ with the private flag clear. Use a fresh uniform request each time. The first signed answer becomes the input to the second comparison. An aligned request gives the certain sign of the dot product and clears the flag. On oblique requests put $f=1/\sqrt5$ and $c=(1-f)/2$.

| Probability | Verdict | Next flag |
| --- | --- | --- |
| $f$ | Sign of the dot product with the current input | Clear |
| $c$ | Fair | Set |
| $c$ | Fair if clear, otherwise use the turn below | Clear |

When the first comparison sets the flag, the last branch of the second comparison uses the projections of $p$ and the new request on the plane perpendicular to $a$. Turn the first projection one pentagon step around $a$. Use a verdict with mean equal to the cosine between this turned projection and the second projection. Discard the flag at the end of each pair. The two fixed hands use opposite steps. The random control chooses between them independently with equal probability for every pair. In the [code](law.py) the hands are $+1,-1$ and the random control is 2. Code 0 disables the flag and is outside this comparison.

The [delivery rule](../janus_exchange/law.py) forwards new openings separately. By induction the openings known by entry $r$ are exactly those within $r$ contacts. Each first copy travels a shortest path and every duplicate carries the same signs. On these two charts every home reaches coverage at entry 5 or 11 respectively. Each writes one last receipt without a reply. A home with a shortest unfinished book can always advance. Each advance reduces the remaining number of entries by one. Given resolved local draws, previous entries determine each new entry in any ready order. A draw whose 64-bit interval straddles an irrational boundary stops the replay. None did so here.

## 2a · What the neighbours can read

At home 0 and the other authors selected in the [plan](PLAN.md), compare three arriving directions with the three new first replies in the service partners’ receipts one entry later. The [reader](reader.py) checks whole books first. It puts first replies in contact order and gives the score only the six signed directions. It hides the input labels, route, previous votes, second replies and earlier local words. The score uses dot products. The cyclic contact convention is supplied.

A vote has predicted mean $h\sqrt5/72$ with $h=+1,-1,0$ for the positive, negative and random hands. The majority bias determines the likelihood of each route. All six vote means fell within their planned bounds. The table gives sums of natural log likelihood ratios against the random hand. A generating hand has to beat **both** alternatives by at least $\ln480\approx6.174$. The [joint error bound](PLAN.md) is 5 percent under the stated independent sampling assumptions.

| Homes | Hand | Mean vote | Negative score | Positive score | Cleared both |
| ---: | --- | ---: | ---: | ---: | --- |
| 20 | Positive | 0.032591 | −52.918 | 25.389 | Yes |
| 20 | Negative | −0.029984 | 5.678 | −33.240 | No |
| 20 | Random | 0.001540 | −22.253 | −5.242 | No |
| 80 | Positive | 0.033564 | −65.950 | 27.870 | Yes |
| 80 | Negative | −0.029992 | 13.484 | −51.703 | Yes |
| 80 | Random | 0.001690 | −27.324 | −10.709 | Yes |

For each hand, 7 authors on 20 homes gave 28,672 comparisons and 31 on 80 homes gave 39,680. The hands share preparations. On 20 homes the negative hand beat random by only 5.678 and random beat positive by only 5.242.

**Control without the vote.** Choose the determinant route at every entry. Summing over the first reply gives the [same transition to the second direction](LOSS.md#what-survives-one-comparison-pair) under both hands. Its second sign is independently fair. Thus the continuing inputs and routes have identical laws by induction. Fresh first replies given those inputs and routes also agree. Matching both replies within a pair can still distinguish the hands.

**Change one opening.** At seed 32 reverse only the verdict of home 0’s first outgoing page with its second sign fixed. Keep the same random tapes. On 20 homes the route and verdicts change at home 1 on entry 1, then verdicts change at homes 0 and 3 on entry 2. On 80 homes the route and verdicts change at home 4 on entry 1. No later authored replies differ on either screen. These comparisons exclude copies. They use twin runs and are calculations on the law. The [loss proof](LOSS.md) applies to distributions, independently of these particular tapes.

**Work back from the readings.** The three pairwise sign distributions within each comparison [select the random hand](ENTROPY.md) by maximum entropy. Adding the mean signed turn alone predicts the wrong split between two kinds of request triples. On [fresh releases](MIXTURE_PLAN.md) all four measured intervals exclude that prediction and contain the prediction obtained by requiring equal responses for mixtures with the same mean. The [derivation](MIXTURE.md) uses a uniform reference on legal pooled books. The choice of constraints and reference remains an input.

## 2b · What the homes agree on

All 20 or all 80 homes can match each opening by origin and contents. Adjacent homes can match the later word of one to a receipt of the other. The entries order these comparisons. A late reader who can see forwarded openings can recover them directly. The loss bound concerns only newly authored replies. It leaves open other preparations and rules with joint memory across contacts. No physical duration, distance, particle identity or curvature follows from these counts.

## Replay

Set `KERNEL` to the [Collider kernel directory](https://github.com/muellerberndt/large-defect-collider/tree/90b2466781e78db6ae7ede7be553e1c8151d2940/docs/kernel). The [extension](collider.mjs) verifies the [pinned files](../janus/pinned.mjs) and runs Janus Turn using the Janus charts and pulses. The Python implementation uses the port rings to determine the angles. Run from the repository root.

~~~sh
m=model.candidate_laws.janus_turn
d=model/archived_laws/janus_turn
out=$(mktemp -d)
python -m "$m.trial" "$KERNEL" > "$out/results.json"
python -m "$m.mixture" "$KERNEL" > "$out/mixture.json"
diff "$d/mixture.json" "$out/mixture.json"
python -m "$m.mixture" --report
python -m "$m.replay"
python -m pytest -q "$d"
~~~

Compare the [stored results](results.json) with the new results by exact digests and counts. Allow rounding in the log scores. The first and last books in each series and the seed 32 controls were checked in three Python ready orders. The [independent replay](replay.py) also reproduced all eight SHA-256 series digests, including receipts and opening deliveries, cycling through the three orders by seed. The two studies used 6,912 and 4,608 settlements respectively. These include matched comparisons.
