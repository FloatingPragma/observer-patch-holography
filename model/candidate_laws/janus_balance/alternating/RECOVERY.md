# Can the clock survive every comparison?

**A fully resolved weak sign prevents certain recovery of an unknown two-level response.** With three parallel copies there is a sharp limit even with perfect joint decoding. A code attaining the limit also removes the first-order signal of the axial turn it is meant to protect.

Experimental Janus Balance. Janus is the reference candidate and the final law is unknown. This calculation tests a proposed repair of the [two hands](ECHO.md) for OPH-03 and OPH-09. It grants an arbitrary qubit input, joint encoding, calibrated filters and unrestricted quantum recovery. These are assumptions of a bound. The executable service has no such encoder. [Checks](test_recovery.py)

## 1 · What is lost in a sequence?

Use the [identified operation](PROOF.md). The sign has effect $E_s=(I+s\eta Z)/2$ on the response along $M$, where $\eta=\sqrt d$ and $Z$ is the axial observable with eigenvalues $1,-1$. A single matrix $K_s$ acts on each branch, with $K_s^*K_s=E_s$. A successful recovery must give the unknown input back up to a known unitary on every preparation. It may read the entire sign history.

For a record $w$ let $K_w$ be the product on that branch. The largest possible contribution to success is $\lambda_{\min}(K_w^*K_w)$. Indeed the recovered branch has effect $p_w I$ and cannot exceed the original effect. Requiring the pure output for every pure input suffices. After undoing the known unitary, each successful matrix must take each ray into itself and so is scalar. This also applies if success combines many records. Conversely the contraction $\sqrt{p_w}K_w^{-1}$ realizes the bound for a nonsingular branch. A singular branch gives zero.

With one input and $n$ successive comparisons, the bound per word is at most $|\det K_w|=(\sqrt{1-d}/2)^n$. Summing gives at most $(1-d)^{n/2}$ even when earlier reports select later axes and unitary corrections. Condition on any independent random controls first. This decay applies at a fixed depth, with the whole unknown qubit passing through every comparison and no protected side memory. Even at an arbitrary stopping time after the first sign, the first two effects bound total success by $1-\eta$. Knowing a particular initial port and writing it again evades this requirement entirely.

## 2a · Parallel repair on the three gateways

Take $N$ two-level systems, each asked once along a fixed local axis. Keep the signs separately and let the effects factor. Let $V$ encode a logical qubit isometrically. In the product basis $z\in\{-1,1\}^N$ put $B_z=V^*|z\rangle\langle z|V$. The compressed effects are

$$
A_s=\sum_z W_{sz}B_z,\qquad
W_{sz}=\prod_j(1+\eta s_j z_j)/2 .
$$

Write $b(H)=\|H-\operatorname{tr}(H)I/2\|_{\rm op}$ for a Hermitian two by two matrix. The best exact success probability is

$$
\sum_s\lambda_{\min}(A_s)=1-\sum_s b(A_s).
$$

For rectangular $K_s V$ the inverse above is the left inverse on its image and zero on the orthogonal complement. Each $B_z$ has rank at most one, so $\sum_z b(B_z)=1$. Each column of the inverse of the one-site stochastic matrix has absolute sum $1/\eta$. Tensoring and using the triangle inequality gives

$$
1\le\eta^{-N}\sum_s b(A_s),\qquad p_{\rm success}\le1-\eta^N.
$$

This limit is sharp. Encode the two logical basis vectors as all plus and all minus on transverse axes. Every $A_s$ has diagonal entries $2^{-N}$ and off-diagonal entry $2^{-N}\eta^N\prod_j s_j$. Applying the separate left inverses attains the limit. On three gateways the best probability is about .727. Requiring no failures would force every compressed effect scalar and hence each rank-one $B_z$ scalar, an immediate contradiction.

### What happens to the desired signal?

Suppose the clock signal is a small **common axial rotation** before decoding. Its compressed generator, in units of half the angle, is $H=V^*(\sum_j Z_j)V$. The same signs give $\eta H=\sum_s(\sum_j s_j)A_s$. Therefore

$$
1-p_{\rm success}\ \ge\ (\eta/N)b(H).
$$

For the transverse code at $N>1$, every logical matrix element of $Z_j$ vanishes. The first derivative of the coherently projected rotation is zero. This statement concerns compression to that code. Motion into other sectors, finite rotations, a recorded phase in a syndrome, joint measurements and different noise mechanisms require separate tests.

## 2b · Consequence for shared readings

Both ends are allowed to compare every sign. The obstruction already holds with that generous access. A proposal for an always available clock should specify which information is protected, which signs remain distinguishable and where its phase is read. Merely putting one independent copy on each gateway fails for this target. The argument does not exclude a classical book that stores an entire word, a subsystem that never underwent the weak question, or an instrument whose resolved outcomes have a common degeneracy.

The [next experiment](WAIT.md) asks both partners about a fixed reference for the intervening signs. It retains the old average action and changes which reports are possible on the unknown input.
