# What 110 can calibrate on one return

**2b · bounded q97 · [five purchases](../CLOCK.md) · both intake priorities at 27.** Start at observer 110's lifetime receipt 15. Require all forward payment paths returning at 110[19] to quote the same total. Under the local price rule below, agreement at this one endpoint fixes the ratios on the [three returns](../three/README.md) and the longer interval, using only payment types encountered on the way to 19. This comparison requires matching the other readers' books with 110's. It places many constraints on the prices.

Let $T_k$ be a path total from receipt 15 to receipt $k$ at 110. Write $X,D,G,Z$ for $T_{k+1}-T_k$ at $k=15,21,28,30$. **Every case gives $X:D:Z=3:1:2$.** The table gives $G/D$ and counts the paths' distinct intake closes and extra edges beyond a spanning tree. Where counts vary by priority, ordinary precedes reversed.

| Purchase | Training closes | Extra edges | Types | Rank | Closes reached with trained types / all | $G/D$ |
|---|---:|---:|---:|---:|---:|---:|
| A | 189 | 104 | 46 | 43 | 2579 / 2579 | 39 |
| 0 | 187 | 103 | 46 | 43 | 2569 / 2570 | 27 |
| 5 | 189 | 104 | 46 | 43 | 2574 / 2574 | 28 |
| 14 | 189 | 104 | 46 | 43 | 2593 / 2593 | 31 |
| B | 191 | 105 | 47 or 49 | 44 or 46 | 2535 / 2535 | 36 |

## Price rule and proof

Follow matched payments between the 162 initially occupied readers. Each edge goes from the close of a consecutive receipt run, through the first service after it, to the close containing the matching receipt. A type $(a,i,n,h,j)$ records the sending run width $a$, issue position $i$ among $n$ issues, receiving run width $h$ and receipt position $j$. Count all issues, including payments outside this set. At the sending close $n$ is the smaller of three and the grant plus receipts less issues since opening. The replay checks this against the book.

By the [service rule](../../../../../SPEC.md), an occupied reader must issue after receiving, at the next half-service. Each selected edge therefore advances one half-service. Equal edge counts between fixed endpoints follow from the construction. To interpret sums as durations, assume one positive additive price per type within each purchase and priority, and agreement of totals on the training paths. The books supply the types and their counts. Neither the prices nor their physical interpretation are measured by counting services.

Count each type along one route to every close on a path to 19. Each extra edge compares its proposed count vector with the chosen vector at its destination. Both routes have a common continuation to 19, so equal totals there force every difference to have zero price. Conversely these equalities imply agreement along every path by successive substitution.

All training routes to 19 have 30 edges. The difference rows have exact rank three less than the number of types. Their kernel is therefore precisely

$$p(a,i,n,h,j)=c+f(h)-f(a),\qquad f(1)=0,$$

restricted to positive prices. Constant prices work by equal path lengths, width differences telescope and the replay verifies independence of the three columns. All nine ordered width pairs occur. Thus positivity is equivalent to $c>\max f-\min f$ on widths 1, 2 and 3. This leaves the overall unit and the two width offsets free within that bound.

Freeze those rows. Discard untrained types. Every remaining comparison reduces to zero against the frozen rows, including all routes to the eight target endpoints, whose widths are one. The route to 110[16] lies in training and has six edges, giving $X=6c$. The endpoints of $D,G,Z$ all lie outside training. Their later matched payments give $D=2c$ and the ratios above without using their equations to determine the price rule. This checks conditional ratios on previously studied books. It predicts neither the future payment routes nor an independently measured elapsed time.

## What changes the answer?

- **Stop at 18.** Even using only types encountered on paths to 18, each of the three ratio tests has a route choice outside the training row span. A sufficiently small perturbation of unit prices in the kernel preserves positivity and training agreement while changing that test. Every such change breaks some later path agreement. Imposing the remaining comparisons on those same types reduces the kernel to dimension three and forces the stated ratios.
- **Include all types.** Replacing 19 with a single return at 21, 22, 22, 23, 19 respectively in table order covers every reachable type. The same kernel and ratios follow on the full paths.
- **Allow sender identity.** On B give every payment price 10,000 and add $+1,-3,-2$ at senders 11, 41, 43 respectively. The [strict order check](../read.py) verifies this change and its negative on the full payment graph. Both preserve every path equality and every recorded order while giving $D=20{,}000$ and $G=720{,}000\pm1$. The dependence on local readings alone matters for B.

## A purchase where 19 is insufficient

On the [pilot with an extra grant at 29](BRANCHES.md), keep the ordinary priority at 27. The interval $D$ takes four edges. Paths to 19 give 22 types and rank 13. Paths to 20 give 37 types and rank 30. At both stops each ratio test admits a route whose price can vary while training paths agree. As in the stop-at-18 control, these changes fail on later comparisons.

Train instead on paths to 110[21]. The 165 closes and 61 extra edges give 40 types and rank 37. The same positive price formula follows. The start of $D$ lies in training and its end lies outside. Using only those 40 types, all 376 extra edges among 2,264 reachable closes agree with the fitted rule. The intervals give $X:D:G:Z=3:2:25:2$, so $G/D=25/2$. This pilot changes both the training needed and the answer.

Run `python3 -IBS rigidity.py` from this directory. [Exact replay](rigidity.py) · [archive checks](../readings.py)
