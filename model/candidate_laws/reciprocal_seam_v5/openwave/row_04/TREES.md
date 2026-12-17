# A later home reading tests colour coherence on every finite tree

[Arrival and guard](README.md) · [v5 release](../../SPEC.md#release-and-detection) · [Survey](trees.py) · [Exact results](trees.json) · [Tests](test_trees.py)

**2a · OW-04.** On **1,202** induced trees of the central registration, start at **every** home in turn. Compare the tag's later probability at that same home on fresh copies with and without an unread position record at the end of period one. All **10,014** launches show a difference by period four. The largest absolute difference across periods 2–4 is at least **1/64** for each launch. Both arms preserve the tag with certainty at every stop.

## What holds beyond the survey

Prepare a single colour 1 or 3 among singles of colour 2 on a finite registered tree with at least two homes. Hold the exterior fixed. These equal charges leave every oriented field unchanged, so the electric phase is common. Each primary comparison records two singles with no colour mark. Every subsequent active edge leaves a spectator unchanged or mixes the two marker positions with stay and hop amplitudes $a=(1-i)/2$ and $b=(1+i)/2$. The same unitary acts for either tag. Thus pooling the terminal labels in a common sharp basis recovers the colour exactly at every age. For a superposed tag the position operation factors from the stored colour. A phase reading would require an additional calibrated basis.

Each holder counts continuing writes including waits from release. Repeat the same priority order, each edge once per period. Pick **any** matched stop and one period later. The propagator $V$ between them uses each edge once. A moving history cannot revisit a vertex since there is no cycle and no repeated edge. The two ends fix the unique possible route, including every intervening stay. Even a history staying at one home must face at least one contact. Thus $|V_{ji}|\le1/\sqrt2$ for every pair.

For the two most probable sites, with probabilities $m,m'$, the sum of their projectors pulled to the first stop has largest eigenvalue $1+|V_{ji}|$. Hence $m+m'\le1+1/\sqrt2$. At one stop $m\le(1+1/\sqrt2)/2$. Then the probability that two independent copies give different sites satisfies

$$
G=1-\sum_i p_i^2\ \ge\ 1/4.
$$

Indeed for $m\le1/2$ the sum is at most $m$, otherwise at most $m^2+(1-m)^2$. A two-site input $(\cos(\pi/8),-i\sin(\pi/8))$ attains equality at both stops. Spread alone does not distinguish a mixture.

## A test using only further free visits

Start sharply at $h$. At the chosen stop the uninterrupted propagator is $W$ and the position matrix is $\rho=W|h\rangle\langle h|W^*$. The control writes the marker position once and never reads that copy, giving $D=\mathrm{diag}(p)$. This leaves every sharp frequency at the stop unchanged. At any later complete period $r$ measured from launch, the remaining evolution is $U^r W^*$, where $U$ is the original period. Hence the free minus copied probability at home is

$$
f(r)=\langle h| U^r W^*(\rho-D) W U^{-r}|h\rangle.
$$

This expression has $f(0)=G$ by algebra. No reverse visit is needed. On $n$ homes it is a sum of at most $n(n-1)+1$ distinct unit-frequency powers, counting phase differences and the constant. If that many consecutive later values vanished, the Vandermonde system would force all coefficients to vanish. Thus **at one of any two stops a period apart**, copying position changes a home probability within that many subsequent period ends.

For any desired accuracy there are arbitrarily late powers of $U$ near identity. Partition the eigenphase torus into small boxes and subtract two widely separated indices landing in the same box. Along these returns $f(r)$ approaches $G$. This existence argument supplies no practical waiting time. The following small-window bounds come from separate calculations.

## What the central homes resolve

Use the [central catalogue](../../cloud/receipts/level202-r13952/catalogue/central.json) for job `20261216-v5-r13952-02`, Level 202, seed 2026120202, shot 0, [manifest](../../cloud/receipts/level202-r13952/manifest.json) SHA-256 `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`. Keep the 15-home enrolled component of observer 0. Retain each connected induced acyclic subset of size at least two with its actual priorities. No selection uses a colour, return or detector threshold. The **984 branched trees** are included. These are fresh isolated launches, separate from the archived arrival on FA.

First home differences occur in 7,919 cases at period 2, 1,680 at 3 and 415 at 4. For instance, launch at 1597150787 on the [six-home example](trees.json) with three writes per period. Differences are $0,0,-1/64$. Absolute errors below $1/128$ per rate preserve at least one contrast on every panel. Allowing the detector at any home gives a difference of at least $1/16$ by period 3. These bounds compare exact probabilities to an exact null. Integer amplitudes over $2^L$ per period suffice for $L\le6$ layers. Fourth-period probabilities have denominator at most $2^{48}$. Tests independently grow the eligible sets and replay the tight home comparison through the registered release with nonzero fields.

**A control on exact recurrence.** A four-home star with hub 1597150785 and leaves ending 0787, 0796 and 1106 has leaf return probability $3213233141/17179869184$ at period 12. Its zero-field period has trace $3a+a^3=(5-7i)/4$. A finite-order matrix would have algebraic-integer trace, impossible here since the trace's squared modulus is $37/8$. In fact every eigenvector touches every leaf. A zero leaf forces zero hub amplitude at its one encounter. At the next leaf a zero incoming hub gives $\lambda x=ax$ for its initial amplitude $x$, hence $x=0$ since $|\lambda|=1$. Continue cyclically, using the eigenvalue condition across the period end. Starting at a zero hub gives the same contradiction. A sharp home thus overlaps every eigenvalue, including 1 from the uniform vector. An exact return at period ends would give finite order. The special four-home **line** recurrence does not transfer to this star.

**Scope.** The marker preparation, common colour calibration, repeated schedule, matched stops and position-copy control are supplied. The theorem tests persistent identity and coherence under free release. It does not imply localization, a binding energy or an absolute lifetime.
