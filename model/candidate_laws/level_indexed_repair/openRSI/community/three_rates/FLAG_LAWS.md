# Simulate the recorded flags directly

**2a · [PC-004369](https://openrsi.foundation/openrsi-physics/commons/p/PC-004369/) · [Exact check](flag_laws.py) · [Transport certificates](signed_weights.json.gz)**

[Changing one mask class](SWITCHES.md) improves the two-index bound below to 0.4819984760.

In the [perfect-word experiment](COMPRESSED.md) every allowed Bell test on **at most three copies** is local through the following rates. Each equation has exactly one root in the displayed interval.

| Number of indices | Equation for p | Interval |
|---|---|---|
| Two | $32p(21-10p+13p^2)=293$ | $0.4771786398<p<0.4771786399$ |
| Any finite number | $640p(3-2p+2p^2)=743$ | $0.4638911241<p<0.4638911242$ |

These are the best rates in the restricted construction below. The [violation above 0.4945918942](../feedback/SECOND_TEST.md) for two indices leaves the physical three-copy threshold open. No unrestricted-copy conclusion or microscopic realization follows.

**What changes?** A hidden instruction activating each copy before it independently succeeds half the time is convenient. The actual records are success flags and the replies to subsequent questions. A distribution of records can have a local model even when inverting the activation procedure gives negative numbers. All probabilities used to generate readings below are nonnegative.

## What the observers must see

Use the preparation reduction and [scalar compression](COMPRESSED.md#removing-the-indices-from-the-finite-check). Condition on a deterministic policy of Bob, with all permitted interleaving of calls. After fixing the sign masks $D,V$, a compressed record consists of a set of successful copies S and one sign $u_h$ per success. The physical path is obtained by giving sign $V_{hi}u_h$ at the index i actually queried at h. Each successful slot requires the corresponding scalar table entries $U_h=u_h$ and $R_h=m_h$, where $m_h=D_{hi}y_i$ is the demand for the submitted word y. The prior on all scalar tables must be uniform. On a given record one choice of $U_h$ or $U_hR_h$ per failed slot must have the joint independent fair law.

Write $q(S)$ for the **total probability of a flag set**, with equal probabilities for its sign strings. We will only use distributions decreasing under inclusion, allowing equality. After mixing over the masks the target is $q(S)=p^{|S|}(1-p)^{3-|S|}$. The conditional Alice replies then agree on every allowed joint and adaptive measurement, by the mask argument below.

## A closure property of insertion and deletion

**Every list passing either [reduction test](COMPRESSED.md#which-lists-need-certificates) supports every decreasing flag law.** This also holds on one or two copies. On two, delete the last sign caller on the double success. Each success set can have its own demand tree.

**Deletion of h.** Let $\eta=\sum_{S\not\ni h}q(S+h)$, where $S+h$ adds h. Then $\eta\le1/2$. Propose the others' record with conditional flag probabilities $q(S+h)/\eta$, simulating with h successful and a prescribed positive sign. Test $R_h$ against its required demand and, on agreement, accept with independent probability $2\eta$. Return $U_h$ on acceptance. Changing this sign does not affect any demands. Given the other tables and the proposal, acceptance has probability exactly $\eta$. Thus rejection leaves the other tables' joint prior intact. On rejection simulate the h-failed list afresh on those same tables with probabilities $q(S)/(1-\eta)$. The unused $U_h$ is fair even conditional on $R_h$ and the others. Skip the proposal for $\eta=0$. Both conditional flag laws are decreasing, so induction applies.

**Insertion of h.** Freeze the scalar table of h. Before simulating, toss a private eligibility coin for **each subset** S of the others, with probability
$$
 \frac{2q(S+h)}{q(S)+q(S+h)}
$$
or zero for zero denominator. On eligible S use the original insertion procedure. Tentatively give h its frozen sign, keep it precisely on a demand match, and take the resulting demands on S. On ineligible S use the h-failed list. Each subset separately gives an allowed reduced tree. This is why the eligibility coins can differ across subsets.

Simulate the other copies with the decreasing marginal $q(S)+q(S+h)$. Each reduced record has the same probability at every freeze and every choice of coins. Thus conditional on that record, the coins and frozen table retain their priors. On eligibility the demand at h is independent of its own sign, so it succeeds with probability one half and returns a fair sign. On failure the sign remains fair even conditional on the relative table entry. The other failed slots satisfy the joint fairness requirement at every freeze. This proves the claim.

## Five flag laws

The entries are weights **per subset**, in order of size. Divide by the final column. H is the half-success product.

| Law | Empty | Singleton | Pair | Full | Divisor |
|---|---:|---:|---:|---:|---:|
| H | 1 | 1 | 1 | 1 | 8 |
| B1 | 4 | 3 | 3 | 2 | 24 |
| B2 | 35 | 25 | 24 | 18 | 200 |
| B3 | 202 | 159 | 138 | 107 | 1200 |
| G1 | 6 | 6 | 4 | 4 | 40 |
| G2 | 192 | 172 | 123 | 123 | 1200 |

Every list supports B1–B3. Lists with two constant demands on triple success also support G1 and G2. On lists admitting reduction this follows from the closure property. On the remaining 4,142 lists the [integer replay](flag_laws.py) checks all three B laws and both G laws on the 680 qualifying lists. It uses the [earlier enumeration and table order](CORNERS.md#what-the-verifier-checks). For weights $(a,b,c,d)$ enter
$$
(a-3b+3c-d,\ 2(b-2c+d),\ 4(c-d),\ 8d)
$$
in the earlier linear mass formulas. These coordinates are used only for arithmetic. With divisor N and certificate multiplier L, each table has NL integer units. Each signed record with f failures must have $8L\,2^f$ times its subset weight. Every transport entry, all residuals, the 64 table totals and all failed-slot products are checked exactly. [Optional search](find_signed.py) regenerates the 13,786 witnesses with NumPy and SciPy.

## Choose the law without biasing the replies

* For two indices use H on one half, a G law on one quarter and a B law on the last quarter by the [sign-call argument](CORNERS.md#a-second-useful-event-among-the-masks). The class selection is independent of V.
* For arbitrary finite indices use H on one quarter and G on three sixteenths, with B on the rest. The [additional deletion events](DELETION.md#four-distinct-questions-at-the-last-caller) give nested available masses of at least $1/4$ and $7/16$. First thin the H event to its stated mass and then the remaining eligible event to the G mass with independent coins. When H is available by deletion or insertion all five laws work there.

Within each class choose the law by fixed private coins. Its prescribed record masses are independent of the demand list. Even in the case of four distinct final questions the [conditional sign argument](DELETION.md#why-the-sign-masks-still-work) therefore applies. First average any mismatch at the last caller j over its unused sign mask. Then average over $D_j$ while retaining the other demand masks. The law selection probabilities after this averaging are independent of the sign masks. Each other successful mismatch thus has its own fresh fair sign. Matches are deterministic given the physical path, and failures already satisfy joint fairness. This proves the required joint law for any one Alice question per copy, including adaptive paths.

## The rates and the limit of this construction

Fix those class masses. Require one symmetric decreasing law on each of B and G, with B supporting every remaining list and G supporting every two-constant list. Keep H fixed. Mixtures within a class are allowed. For a symmetric law let $x,y,z$ be **eight times** the probability of a given singleton, pair and full set respectively. The scaled empty entry is $8-3x-3y-z$.

The [verifier](flag_laws.py) checks the following bounds using the indicated list numbers.

| Class | List | Bound |
|---|---|---|
| B | 5, 197 | $3x+4y+3z\le9$ |
| B | 65, 160 | $3x+8y+6z\le15$ |
| G | 69, 145 | $3x+5y+3z\le10$ |

For each signed record, form the stated combination of the constant and failed-slot products in the code, zero on omitted records. On every eligible scalar table it is bounded above by four times the indicator of a fixed set of tables. Average, use zero failed moments and multiply by 16. The right side is the number of marked tables, and summing the record constants gives the left side. The first and third witnesses are from [the earlier bound](CORNERS.md#a-limit-of-this-argument).

**Two indices.** Put $F=21x+32y+24z$. Adding six times the first row to the second gives $F\le69$ on B. Seven times the third row minus $3(y-z)$ gives $F\le70$ on G. On H it is 77. The average is at most $293/4$. In the target product, $x=8p(1-p)^2$, $y=8p^2(1-p)$ and $z=8p^3$, so $F=8p(21-10p+13p^2)$.

For equality take the first root above. Use unconditional weights $s=(21/20-x)75/4$ for G2 and $r=25(19/20+s/50-y)$ for B2. Give the rest of each quarter to G1 and B1 respectively. This matches x and y. Each selected law attains its class bound, so z matches too.

**Any finite number of indices.** Put $F=3x+4y+3z$. On G we have $F\le10-y$. Since $8-3x-3y-z\ge x$ and $y\ge z$, also $F\le6+4y$. Hence $F\le46/5$ on G. The bound is 9 on B and 10 on H. The resulting average is at most $743/80$, with target $F=8p(3-2p+2p^2)$.

At the second root use G1 throughout G. With $h=1/4$, $b=9/16$ and $g=3/16$, give B3 unconditional weight $s=(x-h-b-6g/5)50/3$, B2 weight $r=25(h+b+4g/5-2s/25-y)$ and B1 weight $b-r-s$. Again x and y agree and equality forces z.

Both target polynomials increase strictly on $[0,1]$. The checker brackets each root by rational arithmetic and verifies nonnegativity and the affine identities at all four corners of the enclosing x,y rectangle. It also checks rational mixtures at $115/241$ and $167/360$. Local thinning gives every smaller rate. For at least two indices the [finite-budget corollary](THREE_LOWER.md#how-far-can-positive-mixtures-go) applies with the new rates.

Run **python3 -IBS flag_laws.py** and **python3 -IBS deletion.py** in this directory. The upper bounds here constrain the indicated method of constructing a model. They give no Bell inequality on the laboratory readings.
