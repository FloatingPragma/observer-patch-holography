# A gap of six predicts another payee's next eight readings

**2a and 2b.** On every one of the 256 [marked releases](RECIPROCITY.md#the-measured-correspondence), one payee sees **six groups between two successive omissions** by F. It can predict from its own book which of the other payee's next eight groups will lack a payment. The two books also give all five calibrated transition frequencies by counting distinct comparisons, without selecting a pre-grant window, a post-grant window or an exposure ratio. The detector must retain the present payments. Changing its memory by one bit changes the result.

## The gap test

P and D record a bit for receipt from F between each pair of successive triples of their own issues. F can compare by counting groups of receipts from P. Use the [same two Level 202 openings and clocks](../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/two_returns/orbit/source/README.md). In cyclic order F's doors lead to Y,V,U. At 663005 the payees (U,V) are (662994,663006). At 1727667 they are (1727676,1728332).

Let $b$ be the end of the six-group gap. If U saw the gap put $\ell=1$, if V saw it put $\ell=2$. **Predict that the other payee misses at $b+\ell$ and $b+\ell+4$ and receives in the other six groups** from $b+1$ to $b+8$. Each payee sees the gap in 64 releases per placement. Continuing the previous offset between payees relative to the new omission would predict a receipt at $b+\ell$ every time. All 256 predictions and all 256 failures of that alternative are checked retrospectively. On the 32 free controls neither payee sees a six-group gap through group 104.

Here is a finite check independent of the dates of the grants. In the [cleared regime](../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/two_returns/orbit/PROOF.md#two-local-counters-suffice) P and D each supply one unit per group. Number F's doors starting at Y and Y's starting two positions before F. At a cut take excesses $(q,t)$ at F,Y and next doors $(i,k)$. Y spends $r=\min(3,t)$, returning a unit if $k+r\ge3$. F then has $w=q+2+[k+r\ge3]$ units available. It spends $\min(3,w)$, advancing its hand and paying Y if its arc covers door zero. Advance Y's hand by $r$ and retain unspent excess and the new Y payment. Door names have only been rotated.

Starting with $q=0,t\in\{0,1\}$ and all hands, the 18 possibilities reduce to ten, then eight, on two applications. On this closed set the two streams each miss once every four groups. The [replay](exposure.py) inserts one grant after **each** possible phase. After at most four more groups the pair is again in the closed set. Here are the exceptional omission spacings, with 4 meaning no change.

| Grant | (U,V,Y) spacings | Number of phases |
|---|---|---:|
| One at F | (6,5,6) or (5,6,5) | 4 each |
| One at Y | (5,4,5) or (4,5,4) | 4 each |
| Two at F | (7,7,7) | 8 |
| Two at Y | (5,5,5) | 8 |

For the first row the omission of V relative to U modulo four changes from $3-\ell$ to $\ell$. This gives the eight-bit prediction. The finite implication concerns isolated grants and sustained inputs. The separate checks on the actual books include earlier grants. Gap six identifies the first row among these alternatives. More complicated drives are outside this identification test.

## Can a third reader tell?

Yes, with a clock calibration. In the [original books](../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/two_returns/orbit/source/books.json.gz), Y (662980 or 1727670) is registered with H (662999 or 1728345). Calibrate once per placement on the free opening with no extras. For each H credit $n$ record $C(n)$, the number of P receipts through that credit. Give Y this correspondence. On every later copy the correspondence is unchanged through H's 104th P receipt. Each H mark $n$ delivered to Y identifies the F payment in group $1+C(n)$, including $C(0)=0$. Y thus recovers its own omissions using just the delivered marks and calibration. No book from U,V or F on the test copy enters this inference.

Use the last gap of length five or six through 104. An earlier gap of five can also come from two units at Y. If its length is $d$ and end is $b_Y$, infer $\ell=7-d$. In the next eight groups U misses at offsets 1 and 5 and V misses at offsets $1+\ell$ and $5+\ell$. All 224 marked releases with this registration agree and all 32 free controls lack this gap. The other 32 releases register X instead of Y. These are comparisons of completed books. There is no claim that Y can announce the prediction before the indicated payments.

The reverse registration can miss the change. Compare each free opening to its earlier and later single-grant copies without an early grant. For $\ell=2$, H's **entire ordinary word and registered Y marks** through its 104th P receipt agree on all 32 comparisons, even though Y identifies the changed response. For $\ell=1$ H distinguishes all 32.

## Which records give the transition counts?

Scan **all** eight-group stretches in the first 104 groups where each payee repeats a four-bit pattern missing once. Let $\ell$ be three minus the gap from U's omission to V's modulo four in the first such stretch. This independently agrees with the gap-six reader. For a stretch starting at $t$, use $j=t+2,\ldots,t+5$. This places a complete period of [three-agreement codes](RECIPROCITY.md#the-measured-correspondence) inside the observed repeat for either lag. Store one entry on first seeing each distinct answer

$$ (v(j),U(j),V(j+\ell)). $$

In a moving repeat the two shifted omissions are adjacent, making two adjacent disagreements and two agreements. The four three-bit codes are $1,5,6,2$ up to rotation. Each fixes the current raw pair once $\ell$ is known. In an aligned repeat the three agreements give 7 throughout, but the current raw pair can be **both paid or neither paid**. Thus six distinct entries occur once both repeats appear. All marked releases have exactly these six. The free controls have just the four moving entries. No grant name or imbalance enters this enumeration.

Even the choice of which pairs to count has a characterization. For setting $i$ read $x_i=c_i c_3$ on each distinct entry, using the [measured comparison columns](RECIPROCITY.md#the-measured-correspondence). Consider a nonzero positive semidefinite bilinear comparison $B$ insensitive to constant offsets and invariant under a common permutation of the list. Its matrix has one diagonal and one off-diagonal value, and row sums zero. Up to a positive factor it must be

$$
 B(x,y)=\sum_{a<b}(x_a-x_b)(y_a-y_b).
$$

Normalize by self-response. For binary columns the ratio $B(x_i,x_j)/B(x_i,x_i)$ is the mean of $x_i x_j$ over both ends of every pair where $x_i$ changes. Pairs without change contribute zero. Therefore the [endpoint frequency](RECIPROCITY.md#one-rule-for-every-preparation) equals $(1+B(x_i,x_j)/B(x_i,x_i))/2$. This derives the conditioning from a stated comparison rule, without separately assuming reciprocity. The replay verifies all 24 columns on the three junction mounts. The correspondence between F codes and that separate instrument remains supplied.

**What is still a choice?** Retaining just $v$ merges the two stopped records. Retaining the preceding U bit as well as the present pair separates three stopped records. In the three instruments the L-to-Z fractions are $1/3,1/4,1/5$ while Z-to-L remains $1/4$. The receipts establish the distinctions. Counting each distinguishable answer once, choosing the memory and using an offset-insensitive bilinear comparison are detector choices. This does not establish that repair implements such a detector autonomously or that an individual outcome is randomly drawn with these frequencies.

Run `python3 -IBS exposure.py` beside [the reciprocal comparison](reciprocity.py). The calculation uses only archived receipts, their digests and finite enumeration.
