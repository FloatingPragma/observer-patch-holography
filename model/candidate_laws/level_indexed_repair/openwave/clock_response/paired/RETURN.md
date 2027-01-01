# What exact restoration says about an instrument

**2a · H at 61, 85 and 109 · [experiment](README.md).** Even a noisy repeated operation with feedback is sharply constrained if it always returns the first answer on its third reading. Under the support assumption below, it must carry a perfectly distinguishable record of the *next* answer too. On this experiment it takes at least three orthogonal alternatives for H's binary reports. Keeping the two observers' answers together raises the minimum to **four or six**, depending on the placement. This is a lower bound for one finite effective description of these readings. The record itself grows and the native controller uses memory.

## The records used

Use the active command and keep the label $i=(B,C)$ on one copy. At H, $C=1$ means no increase of the latest Y mark on the indicated receipt from P. At P, $B=1$ means F paid in that group. The [independent replay](replay.py) verifies the first label comes back on the third reading, and the following counts for the first two. Rows not listed have zero count. Both directions are measured.

| P | Labels $i,j$ | $i$ then $j$ | $j$ then $i$ |
|---|---|---:|---:|
| 662994 | 01,10 | 2 | 6 |
| 662994 | 01,11 | 4 | 12 |
| 1728332 | 00,11 | 3 | 9 |
| 1728332 | 01,10 | 1 | 3 |
| 1728332 | 01,11 | 2 | 6 |

Each placement uses the uniform census of 24 openings. The weight ratio across every edge is three. At H alone the observed ordered pairs are 01,10,11 at either placement. For comparison the matched idle operation has two pairs 00,11. These are exact support statements about the declared finite preparation.

## A repeating instrument theorem

Suppose **the same instrument** accounts for all three observations. On a finite Hilbert space write its completely positive maps as $\mathcal M_i$, with trace-preserving sum $\mathcal M$. A step outputs the reading, runs the feedback and prepares the system for the next reading. All memory needed by the next step must be included. Define effects $E_i=\mathcal M_i^*(I)$. We need two support assumptions.

1. The tested initial density matrix $\rho$ has full support on this space.
2. The nonselective channel has a stationary density matrix $\sigma$ with full support, possibly different from $\rho$. This holds for every unital channel, including a projective measurement with Lüders conditioning followed by a common unitary. It excludes a transient memory that starts blank and irreversibly fills.

Suppose the first and third answers always agree. Then there are two commuting sharp resolutions $E_i,F_j$ of the identity. They encode the present and next readings. On the sector $E_iF_j$ the step outputs $i$ and moves into $E_jF_i$. Hence

$$
 p_{ij}=\operatorname{tr}(\rho E_iF_j),\qquad
 \dim\mathcal H\ge \#\{(i,j):p_{ij}>0\}.
$$

The bound is sharp for every distribution with symmetric support. Give each positive ordered pair one basis vector, weighted by $p_{ij}$ in the preparation. Read its first component and swap the two components. This has a faithful uniform stationary reference, and it generates the full three-reading distribution. The theorem also predicts exact alternation on every later repetition with the same rule.

### Proof

Let $F_i=\mathcal M^*(E_i)$ be the next effect. Restoration says that
$$
 \operatorname{tr}[(I-F_i)\mathcal M_i(\rho)]=0.
$$
Both factors are positive. All Kraus ranges of $\mathcal M_i$ therefore lie in the eigenvalue-one space of $F_i$, since $\rho$ is faithful. These spaces are orthogonal because the positive $F_i$ sum to the identity. They span the whole space since $\sum_i\mathcal M_i(\sigma)=\sigma$ is faithful. Hence $F_i$ are precisely the projections onto these spaces and $\mathcal M^*(F_i)=E_i$.

For the unital adjoint map, positivity of
$\mathcal M^*(E_i^2)-\mathcal M^*(E_i)^2$
follows by writing the map as compression by its Kraus isometry. As $0\le E_i\le I$, we obtain
$$
 F_i=F_i^2\le\mathcal M^*(E_i^2)\le\mathcal M^*(E_i)=F_i .
$$
Taking the expectation of $\mathcal M^*(E_i-E_i^2)$ in $\sigma$ and using stationarity and faithfulness gives $E_i=E_i^2$. For any Kraus operator $K$ of the channel we have $E_j K=K F_j$: sum the positive squares $(E_j K-KF_j)^\dagger(E_j K-KF_j)$ over $K$ and use $\mathcal M^*(E_j)=F_j$. The sum vanishes. Thus $E_j$ preserves the span of the ranges of the Kraus operators of each outcome $i$, namely the range of $F_i$. Self-adjointness implies commutation. Each Kraus operator of outcome $i$ annihilates the complement of $E_i$. Together these facts prove the sector transfer and the probability formula.

## How much calibration follows?

* For H alone, the two alternating sectors 01 and 10 and the returning sector 11 require at least three dimensions. In the unital case, the ranks on opposite directed edges coincide by conservation of trace and the swap of sectors. The nonempty 11 sector and empty 00 sector therefore forbid equal ranks of the two C outcomes. This covers more than the [two-reading unitary exclusion](README.md#the-joint-test-at-h).
* With both answers, the four and six dimensional models saturating the bound admit a diagonal preparation. Pair each B-zero sector with its B-one reverse. For the operator $V$ taking the former basis vectors to the latter, $\rho V=3V\rho$ in this diagonal realization. In any minimal realization the **diagonal weights** in the ordered-pair basis are fixed. Off-diagonal coherence need not vanish. For example a small coherence between a low and its corresponding high label preserves positivity and all readings in the swap model while spoiling this operator identity. Thus even the full paired table does not certify a modular phase.
* Retaining the two measured positions within each four-contact window asks for more information. The same theorem then requires twelve sectors at each placement, since the ordered positions distinguish every $(B,k,d)$ in the [command](README.md#what-p-can-reverse). Even the smaller observation can force extra memory beyond its own alphabet.

These predictions require the mounted operation to admit a closed repeated description. In particular a budget that is depleted after two commands or an unobserved clock controlling a change of operation can invalidate that assumption. The experiment uses funded gates at 66 and 90. The [fourth reading](INTERVAL.md) compares 133 against 85 with the same active feedback and then tests what survives inserting an idle split. The theorem concerns exact census zeros. Small positive errors cannot be rounded to zero without a separate support bound.
