# How close can three levels come to U's paired reports?

**2a · Level-indexed repair v0.1.** U can test a three-level quantum message (a qutrit) even if the laboratory reports results only for pairs of openings. If each pair is a fair lottery between repeatable openings, the smallest possible worst error is **1/6** for either test below. The two tests allow different kinds of shared randomness.

## What U reads

In the [released sign test][test], label openings 54, 3, 14, 1 by $i=xy$ in order $00,01,10,11$. U records whether C paid during the uninterrupted intake containing the sixth receipt from P, then asks the same for S. The laboratory continues a passive copy to finish the second reading. After the common GG prefix the two continuations give

| Full word | P6 | S6 |
|---|---|---|
| GGGG | $1-x$ | $1-y$ |
| GGGT | $x\oplus y$ | $1-x$ |

The [replay](pair_errors.py) checks 24 matched prefixes and all 96 bits for these words on Level 5 and two bounded Level 202 scans, both priorities. Each mount separately gives six pairs per word. Equal weights are supplied. These 72 tables reuse 48 recorded paths. They establish neither a private randomizer nor its isolation.

**Hypothesis for both tests.** Pick one mount. The source privately chooses one of the two members with equal odds. Each member gives the same preparation whichever pair it belongs to. Only a qutrit passes the GG cut. The continuation can be chosen independently after preparation. Its fixed measurement includes any later processing. The decoder has no pair name, extra timing signal or preshared entanglement. Both tests allow private randomness. Use the usual quantum probability and mixing rules.

## Keep both GGGG answers

Decode the two answers to their opening label. Allow an independent classical seed shared by source and decoder. At each seed write $p_i(k)=\mathrm{tr}(\rho_i E_k)$ for the four output probabilities on input $i$. For pair $ij$ let $L_{ij}$ be the probability of reporting a label outside that pair under $(p_i+p_j)/2$. Each wrong output on a given input counts in two pairs, each at half weight. Since $\rho_i\le I$ and the effects sum to $I$,

$$
\sum_{i<j} L_{ij}=4-\sum_i p_i(i)
\ \ge\ 4-\sum_i\mathrm{tr}(E_i)\ \ge\ 1 .
$$

The inequality survives averaging over the seed. Leakage lower bounds total variation distance from the ideal fair pair. Thus even the **mean** of the six distances is at least $1/6$.

## Can the report betray the other opening?

Relax just the preparation rule for the joint test. Let the source use both the selected opening i and its partner j. Choose an ordered pair uniformly, record i separately and give the decoder the three-level message and any independent shared seed as before. Call the decoded label K, let $r=\Pr[K=i]$ and let L be the mean leakage outside the offered pair. Averaging the three preparations for each i still gives $r\le3/4$ by the trace bound.

Afterwards give a reader **only i and K**. When $K\ne i$, guess K for the partner. Otherwise draw uniformly from the other three labels. The success probability is
$$
 1-L-r+r/3\ \ge\ 1/2-L.
$$
At zero leakage this predicts at least one correct guess in two for a question with uninformed success one in three. This applies to an actual ordered choice. A laboratory that prepares a pair as a unit need not assign a member.

The prediction is sharp for $0\le L\le1/6$. Use a shared uniform omitted label and three distinguishable symbols for the remaining labels. Report i when available. When omitted, report j with probability $1-4L$ and each of the other two available labels with probability $2L$. Given $K=i$ the partner is uniform. Otherwise the chance that j equals K is $1-4L$, at least the probability $2L$ for each rival. Even the optimal reader gets exactly $1/2-L$. The joint output on a fair pair has total variation L from the ideal distribution.

This also gives a sharp information bound in bits. Write $q=1-r\ge1/4$. For $K\ne i$, the posterior uncertainty about j averages at most $h_2(L/q)+L/q$ by first reporting whether the guess K failed, then one bit on failure. For $K=i$ it is at most $\log_2 3$. Therefore
$$
 I(j;K\mid i)\ge q\,[\log_2 3-h_2(L/q)-L/q]
 \ge \tfrac14 [\log_2 3-h_2(4L)-4L].
$$
The bracket is nonnegative and increases with q on this range since the binary entropy plus its argument increases up to $2/3$. The construction attains both inequalities. The reader receives no copy of the seed.

**Benchmark limit.** [PC-005650](https://openrsi.foundation/openrsi-physics/commons/p/PC-005650/) allows an input-dependent classical message. Sending i classically already reproduces the reports here. Testing that broader model needs a different preparation and a genuine later choice of measurement.

## Keep only answer frequencies

Here source and decoder share **no seed**. Read $X=x$ and $Y=y$ by complementing GGGG's answers, and $Z=x\oplus y$ at GGGT's P6. Allow even three incompatible binary measurements. Score the absolute error in each yes probability. Each pair fixes one bit and balances the other two. Let $d_Q$ be the larger wrong-answer probability on the two constant pairs for question $Q$. Then

$$
d_X+d_Y+d_Z\ \ge\ 1/2 .
$$

First replace each input by a pure state without increasing any of its three errors. Minimize the third error with the first two bounded by their original values. Choose an extreme optimizer of this compact convex problem. A rank $r\ge2$ solution admits a nonzero Hermitian perturbation on its support preserving trace and both constrained values, since $r^2>3$. Small changes of either sign remain feasible, contradicting extremality.

The four resulting unit vectors $\psi_i$ are dependent. Take $z_i=c_i\psi_i$ with $\sum_i z_i=0$ and $\sum_i |c_i|^2=1$. For question $Q$ splitting $ij$ from $kl$, let $E$ predict the $ij$ side. Write $v=z_i+z_j=-z_k-z_l$. By Cauchy–Schwarz on the wrong side,

$$
\|\sqrt E\,v\|^2
\le (|c_k|^2+|c_l|^2)
\sum_{a\in\{k,l\}}\langle\psi_a,E\psi_a\rangle
\le 2d_Q (|c_k|^2+|c_l|^2).
$$

Use $I-E$ on $ij$ to get $\|v\|^2\le2d_Q$. Fix $i$ and sum over its three partners. Expanding gives $\sum_{j\ne i}\|z_i+z_j\|^2=1$, proving the claim. Some constant pair therefore misses by at least $1/6$.

## Sharpness and controls

Use the [sign fit][fit] with $s_i=((-1)^x,(-1)^y,(-1)^{x+y})$ and effects $s_i s_i^\dagger/4$. Prepare $s_i/\sqrt3$ per member and relabel the output by the requested word. Each input gives its label with probability $3/4$ and each other label with $1/12$. A fair pair gives $5/12$ on each member and $1/12$ elsewhere. This attains both bounds, with zero error on balanced bits.

* **Change the preparation.** As in [the six-pair fit][fit], preparing $(s_i-s_j)/\sqrt8$ directly gives the ideal table exactly. This uses the pair identity. Sending one of four classical labels also fits exactly and respects the lottery. If the decoder learns the pair separately, one bit selects its member.
* **Share a seed and discard joint frequencies.** Translate $xy$ by a uniform shared two-bit XOR. Send an orthogonal flag for translated $00$ and three real unit vectors $120^\circ$ apart in its perpendicular plane for the others. In translated coordinates $(X,Y)$ or $(Z,X)$ report $00$ on the flag. On the plane report $01$ or $10$ by the positive or negative eigenspace of the difference of their projectors. Undo the translation and apply the indicated complements. The eigenvalues are $\pm\sqrt3/2$. Each of $01,10$ is misread with probability $(2-\sqrt3)/4$, and $11$ gives the two guesses equally. Thus each bit flips with probability $(3-\sqrt3)/8<1/6$ on every input. Balanced bits stay balanced. A pair differing in both bits leaks $1/4$. This counterexample supplies two answers together. The [single-question optimum](TRINE.md) concerns a different score.

For a physical test, isolate the private choice and keep U's joint GGGG report. An upper bound below one on the **sum** of the six leakage probabilities, including uncertainty, excludes the stated qutrit model even with a shared seed. The archive gives zero on the supplied regroupings. It leaves the physical channel across the cut open.

Run `python3 -IBS pair_errors.py` here. It checks the [books][books] against the decompressed SHA-256 in the [released reader][reader] and tests the constructions with exact arithmetic.

[test]: https://github.com/FloatingPragma/observer-patch-holography/blob/94dca8b5fdfc689566071e698d01eb017fc431b3/model/candidate_laws/level_indexed_repair/experiments/collective_current/phase_transport/half_rate/independent_time/SIGN_TEST.md
[fit]: ../../experiments/collective_current/phase_transport/half_rate/independent_time/SIGN_FIT.md
[books]: ../../experiments/collective_current/phase_transport/half_rate/independent_time/sign_test.json.gz
[reader]: ../../experiments/collective_current/phase_transport/half_rate/independent_time/sign_test.py
