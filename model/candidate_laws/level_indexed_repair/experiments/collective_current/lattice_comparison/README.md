# Can two equally funded experiments have a positive transfer?

**2a · OPH-02/09 · OW-29/30 diagnostic.** Yes, for a particular comparison between two copies. Six observers report which one paid the collector. Compare a balanced pair of deposits on one copy with two independently chosen deposits on the other. The correlations of all twelve outlet readings follow an exact diffusion equation. Make the second deposit repeat the first and a measurable component now alternates forever. Each deposit separately still has the same odds at either source.

The two inputs and the weighting are laboratory choices. The test gives no free wave, elapsed time, particle mass or quantum origin for the odds.

[Design and prior knowledge](PLAN.md) · [Native acquisition](acquire.py) · [Payment records](books.json.gz) · [Independent reader](read.py)

## What the observers record

Take the [whole Level 0 opening](../../../openwave/free_persistence/README.md), placement 1, seed 5007, ordinary receipt priority, four units per worker, home 19 collecting. After initial clearance fund one unit at worker 0 or 1, always clearing before the next deposit. Call these actions A and B. The [earlier census](../../../openwave/charge/coverage/README.md) predicted 972 distinguishable preparations.

We acquired both continuations at **every** preparation. For economy the acquisition merges visits with identical ready hands. The reader reconstructs these from the opening tickets alone. With one resident per worker, a single grant leaves just one possible payer at each transfer until collection. Counting issues recovers the next door. Further grants give the same future directional words from equal hands because neither the earlier clock readings nor the messages steer payments. The reader matches every working issue to its reciprocal slot and checks all words. A sponsor's own directional words, compared on separate copies with up to five chosen deposits, distinguish 326, 867, 962, 971 and finally all 972 classes. These classes concern future responses. Earlier histories and absolute dates can differ.

On fresh copies pay B, B, A, B, then A. The table of single responses predicts the last A window's 38 books and worker 0's two receipt dates, beginning with its own prior credit and adding only its receipts. **972 of 972** agree under reversed traversal of independent work. This checks composition within the census. The numbers of deposits and the window boundaries come from the laboratory. Observers date receipts locally.

For a preparation x, let F(x) consist of six indicators for which outlet among workers 32–37 pays to collection after A, and six more after B on a separate copy. These are sender records. The collector keeps no notebook. The table weights each preparation equally. A and B are commuting permutations of it, checked exhaustively. This makes the measured response process stationary for independent repeated blocks. The weights do not describe how often classes arise on cold openings.

## A comparison using only forward payments

Each block funds two deposits on each copy. One copy always receives A then B, denoted S. The other receives AA or BB with probability r/2 each and AB or BA with probability (1−r)/2 each. Choose blocks independently. At block k compare F of the two resulting preparations. Subtract the same table mean on each side. Write C(k) for the resulting 12 by 12 matrix averaged over preparations and input words.

Let D be A followed by the inverse permutation of B. Since B repeated 162 times restores the class, D to power j can be tested by j deposits at A followed by 162−j at B, for j from 0 to 161. Only the responses return. No payment is undone. The six D cycles each have 162 positions.

Reindex the uniform initial class by S to power k. All actions commute. Relative to the balanced copy the other copy advances by D, its inverse or the identity. Thus for centered profiles f and g, their entry of C(k) equals the uniform inner product of f with T to power k applied to g, where

$$
T=(1-r)I+\tfrac r2(D+D^{-1}).
$$

At independent fair choices, r = 1/2. The transfer is $(I+D)^*(I+D)/4$, positive on **every** profile. A site-reflected time kernel $C(i+j)$ is a Gram matrix of the transferred profiles. A link-reflected kernel $C(i+j+1)$ inserts one extra positive T and remains positive. For the corresponding stationary relative walk this extends to products of readings on either side by conditioning on the middle state or middle edge. The two-copy experiment directly checks the two-point matrices only.

On a cycle with angular step q, the eigenvalue is $1-r+r\cos q$. Fair choices give $\cos^2(q/2)$, with a small-q decrement quadratic in q. Here q is conjugate to the relative preparation index. It is no measured spatial wave number. The constant part on each cycle survives, giving a limiting connected trace of 941/13122 at fair choices.

## What breaks the fit

The reader enumerates all donor words through four blocks and compares every entry against an independently propagated nearest-neighbour stencil for the fair comparison. All 720 entries agree. These are exact calculations from measured transitions, without fresh runs for each word.

| Comparison | Trace C(0) | Trace C(1) | Trace C(2) |
| --- | ---: | ---: | ---: |
| Balanced reference, fair deposits | 3644/2187 | 10643/8748 | 2357/2187 |
| Unchanged reference, fair deposits | 3644/2187 | −9097/34992 | −13735/139968 |
| Balanced reference, repeated donor | 3644/2187 | 3355/4374 | 2429/2187 |

The unchanged reference already has a negative trace at one block. With repeated donors the trace rises from one block to two, impossible for a positive self-adjoint contraction. Both failures concern instantaneous readings taken as even under reflection.

There is an exact threshold for a collective test. Average each outlet indicator with alternating signs over the 162 equal-budget challenges above. Shifting one position reverses that average. Its total squared weight over all channels and the uniform table is **32/6561**, measured from the books. Its lag-one product is therefore $(1-2r)32/6561$. It vanishes for independent choices and is negative for any r above one half. For r at most one half, T is a mixture of the identity and the positive fair transfer. This gives a sharp boundary for these collective comparisons. The oscillation at r = 1 comes from the input correlations. It supplies a control for interpreting a rhythm as a wave.

## Reproduce

Run `python3 -IBS read.py` here with Python 3.13. To repeat native acquisition with the [law's dependencies](../../../requirements.txt) and a C compiler run `python3 -IB acquire.py`. This compares to the archive in memory. The archive holds each trial's starting and ending sponsor credit and the 38 compact words in worker order. Each row contains the A and B trials followed by the last window of the separate five-deposit check. Rows are in breadth-first order, trying A before B.

[Predicting a second harmonic](harmonics/README.md) tests the same inference on a single observer’s payer sequence. Two positive transfers agree on the first decay and disagree on the second.
