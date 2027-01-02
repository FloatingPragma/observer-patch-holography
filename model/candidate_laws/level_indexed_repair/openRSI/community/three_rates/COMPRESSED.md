# A three-copy Bell model through 9/19

**2a · [PC-004369](https://openrsi.foundation/openrsi-physics/commons/p/PC-004369/) · [Integer verifier](compressed.py)**

In [Titov's perfect-word experiment](https://github.com/DTitovAI/physics-commons-research/blob/cff1292a442a4bbcc01730b22a27619b3090fbe2/pc-4369-locality-cutoff/proof.md), every allowed test using at most three copies is Bell-local for

* $p\le9/19\approx0.47368421$ with two indices,
* $p\le22/49\approx0.44897959$ with any finite number of indices.

The [analytic bound](THREE_LOWER.md) gave $0.44063405$ at two indices. The [second inequality](../feedback/SECOND_TEST.md) gives a violation above $0.4945918942$. These leave an interval for the true three-copy threshold and do not settle unrestricted copy budgets. The input laws here are supplied experimental probabilities. A microscopic realization is a separate premise.

The proof replaces all the different index choices by **one sign demand per successful copy** after fixing auxiliary random signs. A finite transport then simulates each reduced list of demands. We certify every required transport by nonnegative integers, using the same distribution of Alice tables across all Bob settings.

A [second split by policy order](CORNERS.md) raises the two-index result to 0.4760369624. See [all index counts](ANY_INDICES.md) for further improvements.

## The record to reproduce

On each copy Alice asks $(i,b)$, $i\in[k]$, $b\in\{0,1\}$. Bob enters a sign word $y$ and receives a flag with success probability $p$. He then chooses $j$ and gets a fair sign $z$ on success, a dummy on failure. Given his record, Alice's sign is $z y_j^b$ on a successful match $i=j$ and fair otherwise.

Use the [preparation reduction of Zhang and Cui](https://github.com/DelicateNorman/pc-4369-feedback/blob/45f7e0283404c47f615bc596451771ec5b847501/submission/proof.md), also described [here](THREE_LOWER.md). A fixed full preparation transcript imposes separate prefix conditions on the copies. Untouched copies retain their independent laws. If either laboratory has finished a copy, only a one-party continuation remains. After Bob has entered a word alone, a success can use shared independent fair signs $W_i$ with replies $W_i y_i^b,W_j$ for Alice and Bob. Failure needs only a local fair sign. Condition on these resources and the policy coins before the external settings.

Pad to three untouched copies and complete unused calls. Fix any deterministic Bob policy for an external setting. Prescribing a success set $S$ and signs $z_S$ determines his path. For $f=3-|S|$ it must have probability
$$
 w_p(S)=(p/2)^{3-f}(1-p)^f.
$$
Given this path, any one question per copy at Alice must have the product of the conditional laws above. These probabilities suffice even for adaptive Alice, by using the settings along each of her paths. Average over the fixed resources at the end. This is an ordinary Bell model for the two laboratories' records. Bob's hidden simulator may sample a whole path together.

## Removing the indices from the finite check

Share mutually independent fair signs $U_h,R_h$ for each copy $h$ and $V_{hi},D_{hi}$ for each copy and index. Alice answers
$$
 A_h(i,b)=V_{hi} U_h (D_{hi} R_h)^b .
$$
This even has the independent uniform table law, by conditioning on all $U_h,R_h$.

Fix $D,V$. Prescribe flags $S$ and a sign $u_h$ for each $h\in S$. Replay Bob's original policy, giving him $z_h=V_{h j_h}u_h$ at each successful query and the dummy otherwise. This defines the scalar demand
$$
 m_h(S,u)=D_{h j_h} y_{h,j_h},\qquad h\in S.
$$
For fixed $S$, the successful sign calls form a decision tree. Each demand is known before the corresponding sign is read. In particular it is independent of its own prescribed sign. This permits full interleaving of the original calls. The reduced tree may use knowledge of $S$.

For each reduced list we need a joint distribution of the uniform 64 scalar tables $(U_h,R_h)_{h=0}^2$ and compressed records $(S,u)$. Its record masses will be specified below, independent of $u$ on each $S$. Require

1. on success, $U_h=u_h$ and $R_h=m_h(S,u)$,
2. given each record, any one of $U_h,U_h R_h$ per failed copy gives independent fair signs.

A joint distribution implements Bob's local response by conditioning on the scalar table. For fixed $D,V$ the map from compressed to physical records is bijective. Indeed, following the actual physical path recovers $u_h=V_{h j_h}z_h$ at each successful call.

To see why the two conditions suffice, fix a physical path. Its indices and words are now fixed. In each use below the path mass depends only on $S$ and possibly $D$, never $V$. Thus $V$ is still independent uniform given this path and $D$. Conditional on all $D,V$ and the path, failed Alice replies are independent fair by condition 2. At a successful match Alice gives exactly $z_h y_{h,j_h}^b$. At a successful mismatch she gives
$$
 V_{hi}V_{h j_h}z_h(D_{hi}D_{h j_h} y_{h,j_h})^b .
$$
Each mismatch has its own fresh $V_{hi}$. Averaging over $V$ therefore supplies the required independent fair signs, regardless of how those masks may have affected counterfactual paths.

## Two target distributions

For arbitrary $k$ we require the record masses $w_{22/49}(S)$ on every reduced list.

For $k=2$, let $A$ be the copy receiving Bob's first word $y$ and set
$$
 E=\{D_{A1}y_1=D_{A2}y_2\}.
$$
The first word and copy are fixed before any responses, so $E$ has probability $1/2$. On $E$ the demand on $A$ whenever successful is constant. At half success, choose the flag on $A$ by testing $R_A$ against that constant and give sign $U_A$ if successful. With this outcome fixed, the remaining two copies have a valid demand tree on each success set, by feeding the fixed outcome in the original trees. Their half-success model is proved below. Failed $A$ retains its fair $U_A$. This gives $w_{1/2}(S)$ on $E$.

On the complement require
$$
 w_*(S)=2w_{9/19}(S)-w_{1/2}(S).
$$
Averaging over $D$ now gives exactly $w_{9/19}(S)$. Both target distributions are positive. To check this and to simplify the proof for some lists, activate each copy independently with probability $2p$, use rate $1/2$ on active copies, and force the rest to fail. This produces $w_p$ by the affine dependence of each copy law on its rate. For $w_*$ double the resulting activation masses at $p=9/19$ and subtract one from the mass of the full set. This mass remains $2(18/19)^3-1>0$. Forced failures can use independent unused scalar tables. Hence lists that work at half success and on all proper subsets also work for both targets. For every smaller physical rate thin the successes independently in the completed product model, hiding discarded replies before using them in the policy. A discarded success gives Alice a fair answer. Substituting a smaller rate directly into the residual formula need not give nonnegative masses.

## Which lists need certificates?

At half success, a copy with fixed demand can use the equality test against its relative sign $R_h$ and return $U_h$. The following two rules extend this argument. The [earlier elimination](../feedback/THREE_TEST.md) and [insertion](../feedback/INSERTION.md) rules are included explicitly for the scalar problem.

**Deletion.** Suppose changing $u_h$ never changes any demand on the same success set. Simulate the remaining copies at half success in the list where $h$ succeeds with prescribed positive sign. For the resulting record of the others, test $R_h$ against the demand at $h$. Equality has probability $1/2$ conditional on all other tables and the proposal. On equality keep the proposal and return $U_h$. The other demands remain valid for this sign. On rejection discard the proposal and simulate the $h$-failed list on the same remaining tables with fresh coins. These tables keep their joint prior under rejection, and $U_h$ remains unused and fair even conditional on $R_h$ and all other variables. This gives both requirements on every path. For one or two copies deletion always applies, since on the two-success set the last sign cannot affect any demand and singleton demands are constant.

**Insertion.** Freeze $U_h=t,R_h=r$. For each record of the others tentatively insert a success with sign $t$. Keep it if its demand is $r$, otherwise insert failure. Use the remaining demands on the resulting record as a new list for the two other copies. Check, for all four freezes, that each singleton demand is constant and the two-success demands admit a decision tree. If so, simulate that reduced list at half success and restore the insertion. For each prescribed record of the others its probability is identical for every freeze, and its failed readings have the same independent fair law. Hence conditioning on that record leaves $(t,r)$ uniform. The proposed demand at $h$ is independent of $t$ for the fixed other signs. Each accepted sign has probability $1/4$, and on rejection $t$ is still fair. The checked reduced demands ensure every other success is matched on the restored record. This proves both requirements including joint fairness on failures.

Both tests concern the compressed demand lists only. No physical flag is discarded from the statistics.

## Exhaustion and integer replay

Flip the coordinate sign $R_h$ and all its demands as needed to make each singleton demand positive. This preserves the uniform prior and failed-slot tests. A two-success set has 12 possible demand maps. In the four bits giving the first demand for each value of the other sign and vice versa, at least one two-bit pair must be constant. This counts $16-4=12$. Permute copies so the first sign queried in the three-success tree is at copy 0. It has two possible constant demands and on each sign branch the remaining pair has 12 possibilities. Thus there are
$$
 12^3\cdot 2\cdot 12^2=497664
$$
normalized lists, allowing even combinations of different success sets that may never arise together on a physical policy.

The verifier exchanges copies 1 and 2 and independently reverses any sign coordinate $u_h$ together with $U_h$. These 16 transformations preserve both targets, eligibility and failed-slot tests. It takes a least representative of the three pair maps and then a least triple map under the transformations fixing those pairs. It checks deletion and insertion on these representatives. For each of the 4,142 remaining lists it verifies one certificate for each target.

Run `python3 -IBS compressed.py` beside [the arbitrary-index data](compressed_22_49.json.gz) and [the two-index residual data](mixture_9_19.json.gz). Both are gzipped JSON arrays. Each row begins with the pair and triple numbers in the verifier's enumeration and a positive integer $L$. Write $n/d$ for the displayed rate. The unit of joint mass is $1/(64 L d^3)$. Each scalar table must therefore have mass $L d^3$ in integer units.

Records are triples in lexicographic order with digits failure, positive, negative encoded by $0,1,2$. Tables are lexicographic triples whose digit is the negative-sign bit of $U_h$ plus twice that of $R_h$. For each record except all failures, list the integers for the eligible tables in order. There are $4^f$ choices, hence $6\cdot16+12\cdot4+8=152$ integers per row after the initial three entries. Give every table's residual mass to the all-failure record.

The verifier checks nonnegativity and, for **all** records including all failures, that

* the total in integer units equals $L(2n)^{3-f}[4(d-n)]^f$ for the first target, or twice that expression minus $L d^3 2^f$ for the residual target,
* the weighted sum of each nonconstant product choosing one of $1,U_h,U_hR_h$ on every failed slot is zero.

The latter tests imply the full joint law by expanding the product of the desired sign indicators. A linear program found the integers. The replay uses only the standard library and checks the whole proof by exact arithmetic, without trusting the solver.

For optional independent regeneration run `python3 -B find_compressed.py OUTDIR` in this directory with NumPy and SciPy installed. The [search](find_compressed.py) writes new files to the specified directory. It treats the all-failure masses as slack during the search, then runs the exact including-failures check. Different solver versions may return different feasible certificates.

## Other finite budgets

The [positive mixture theorem](THREE_LOWER.md#how-far-can-positive-mixtures-go) applies directly with $m=3$ and the improved rates P here. In particular, for two indices and $N\ge3$ it gives
$$
 p_N=\frac{1/4}{1-17/(12N)}=\frac{3N}{12N-17}.
$$
At $N=4$ this is $12/31$. For any fixed larger alphabet one can use $q=2^{-k}$ and $P=22/49$. The improved bounds still tend to q. The exact thresholds under general laboratory protocols and the all-copy problem stay open.
