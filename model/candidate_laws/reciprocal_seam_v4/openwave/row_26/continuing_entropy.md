# Do successive reports supply the missing entropy?

**Two fresh sources give the desired entropy slope. Reusing one source gives a different answer, even with arbitrarily many messages.** A pair of measurements at either end of the experiment accounts for the entire difference. This test rules out one suggested way of identifying the boundary term. The original finite entropy maximum survives.

[Results](continuing_entropy.json) · [Record calculation](continuing_entropy.py) · [Independent matrix checks](test_continuing_entropy.py) · [Live echo](../row_27/live_tags.md) · [Initial entropy](relay_entropy.md)

## 2a · Use the same source through the whole experiment

Use the [registered D, G, H, I](colour_ruler.md) in the nine-holder Level 202 trial, release `20261203-electric-seams-v1`, run `level202-r3000`, seed 2026120202, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. The registration comes from the archive. These continuing releases are simulated. As in the [two-tag experiment](../row_27/live_tags.md), D inserts an independent random three-colour name at local records 0, 5, 10, … . H compares it at its own records 2, 7, 12, … . Observers include waits and exchange the labels after the tests. The alignment and local interventions are supplied. Use the same four random common bases, uniform bystanders and initial GH odd probability p. The first active GH probability is \(s=(p+1/3)/2\).

The proposed boundary reading is the **sum of the marginal answer entropies**. At each chosen stop, H reports a match or one of the two other names, ordered randomly. Estimate the match probability M on repeated trials. Count every answer. Pool the settings and keep only that trit. Its entropy is \(U(M)=h(M)+(1-M)\log 2\), with h binary entropy. M includes the one-third baseline subtracted from F in the echo comparison. Use fresh trials to estimate different endpoints, preserving the specified history before each stop. The [full joint word](joint_answers.md) tests a different register that retains both trits and conditions on the sent names and bases.

Between reported stops give H the same local operation each time. After averaging its private settings and outcomes it multiplies each traceless component by a and leaves the uniform part fixed. The range \(-1/8\le a\le1\) includes no intermediate reading (1), random common-basis measurement with the post-measurement colour retained (1/4), the live reply with its random label forgotten (0), and a uniform choice of the eight nonidentity three-colour shift and phase products (−1/8). The last operation follows by subtracting identity from a full nine-setting depolarization. Keep all responses. No intervention reaches I. G meets a fresh D and the same H and I each cycle.

## What changes

The reference is \(s=1/3\). There the marginal matches are all 1/2 and \(U'(1/2)=-\log2\). Two independently prepared first messages have \(M'=1/2\) each, cancelling \(h'(1/3)=\log2\). On one continuing release, the following are derivatives per s. Each is determined by the two endpoint frequencies at p=1/6 and 1/2 since propagation of the initial mixture is linear.

| H between tests | First match slope | Second | Third | Residual after two, in units of log 2 | Limiting residual |
|---|---:|---:|---:|---:|---:|
| Unread | 1/2 | 1/8 | −1/32 | 3/8 | 1/3 |
| Random basis | 1/2 | 1/32 | −1/512 | 15/32 | 7/15 |
| Uniform replacement | 1/2 | 0 | 0 | 1/2 | 1/2 |

Even a **general fixed first channel on H**, independent of D's secret label and preparation, gives the same second slope \(a/8\) with \(a=(\sum_j|\operatorname{tr}K_j|^2-1)/8\) for its Kraus operators. Indeed the GH perturbation is proportional to the centred swap. Contraction with the same swap after the channel gives the sum of squared traces minus one, divided by the original value eight. Trace preservation and Cauchy–Schwarz give the stated range. G's contact with fresh uniform I halves that correlation. Consequently the two-use residual is at least \(3\log(2)/8\), as in the [Lean bound](../row_27/LiveTags.lean). For more visits the proof below uses the stated isotropic operations.

## An exact identity for every length

At the start of period n measure the GH and GI odd probabilities on separate copies. Let \(x_n,y_n\) be their slopes per **initial p**, so \(x_0=1,y_0=0\). The [two-contact transmission theorem](colour_ruler.md) gives \(M_n=5/12+p_{GH,n}/4\) even with correlated spectators. Thus \(dM_n/ds=x_n/2\). Set \(K_n=x_n+(a/2)y_n\). Then

\[
 K_{n+1}=\frac a4 x_n+\frac a2 y_n,\qquad
 (1-a/4)\sum_{n=0}^{N-1}x_n=1-K_N .
\]

To see why, centre each odd projector by subtracting \(I/3\). Write P for GH, Q for GI. For the two registered turns \(U=U_{GI}U_{GH}\), direct multiplication gives
\(U^\dagger(P+Q/2)U=P/2+Q\).
The H channel multiplies P by a and leaves Q fixed. At the other end DG with a new uniform D halves both operators on G. Combining the three facts and subtracting adjacent K readings proves the identity. Other contacts never reach the retained triple before the next replacement of D. The [matrix check](test_continuing_entropy.py) verifies the two-turn identity on all 27 colour columns. [Lean](ContinuingEntropy.lean) checks the finite sum and a strict lower bound of 1/12 in units of log 2 given the recurrence and norm bound.

## Why waiting longer cannot close the gap

Use the Hilbert–Schmidt norm. The initial derivative on GHI is P/6. P and Q are orthogonal, each of squared norm six. Write \(L\) for the orthogonal projection that replaces G by a uniform colour. The next fresh DG acts as \((I+L)/2\). After the first period, the derivative relative to the initial factor 1/6 is \(aUPU^\dagger/2\). Its projection by L is \(a P_{HI}/4\) with the same centring. At the second DG the squared norm relative to the launch is therefore \(7a^2/64\). All later operations are contractions. Thus for \(N\ge2\),

\[
 |K_N|\le\sqrt{1+a^2/4}\sqrt{7/64}\le\sqrt{35}/16 .
\]

The slope of \(h(s)+\sum_{n<N} U(M_n)\) at the reference is at least
\((8-\sqrt{35})\log(2)/24>0\). For a single report it is \(\log(2)/2\). This uniform bound applies even if only selected final copies can be read without disturbing earlier contacts.

For the limit, the derivative stays in the traceless permutation span. Equality in the fresh DG contraction requires independence of G, leaving only the centred HI swap in that span. A full pair of turns sends this direction to one with nonzero Q overlap, \(\operatorname{tr}(Q U P_{HI}U^\dagger)=3\). The H channel leaves this overlap intact. No nonzero direction can preserve norm for two successive periods. Compactness in finite dimension gives geometric decay, so the limiting residual in units of log 2 is \(1-2/(4-a)\).

## 2b · Scope for gravity

The six even and three odd names still give the exact stationary [sector entropy](relay_entropy.md). No sum above has the derivative of their unresolved entropy at that reference. Reinitializing GH between messages restores the two-copy cancellation. Counting both as evidence about one continuing physical boundary would change the preparation. The test leaves the choice of the regional algebra, proper volume, geometric area and coupling open. It makes no assumption about a clock shared by D and H.

Run `python -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.continuing_entropy` at the repository root.
