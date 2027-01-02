# When every copy can steer every other copy

**2a · A partial result on [PC-004369](https://openrsi.foundation/openrsi-physics/commons/p/PC-004369/) · [Exact checks](insertion.py)**

Alice and Bob can get a Bell-local table even if **each successful sign can change the question on every other copy** across the possible records. For the family below the sharp threshold for all such tests is $p=1/2$, independent of the number of copies or indices. At two indices the time-ordered hidden-variable threshold is $1/4$. We allow different demands at the same index on different branches.

The distinction is between two predictions. Can a local model reproduce the records after the laboratories have fixed their external settings? Can it also commit to Bob's flag before his later question becomes available at the hidden-variable level? The result separates these requirements for a class of tests. The problem asks about **every** allowed finite test. A realization of these input probabilities in a microscopic law is a separate question.

## What the laboratories compare

Use [Titov's experiment](https://github.com/DTitovAI/physics-commons-research/blob/cff1292a442a4bbcc01730b22a27619b3090fbe2/pc-4369-locality-cutoff/proof.md). Alice requests $(i,b)$, with $i$ one of $k$ indices and $b=0,1$. Bob enters a word $y$ of $k$ signs, obtains a success flag with probability $p$, then asks for index $j$. On success he gets a fair sign $z$. Conditional on this record Alice gets $z y_j^b$ at $i=j$, a fair sign otherwise. On failure Bob gets a dummy reply and Alice a fair sign. A time-ordered local success requires $A(j,0)A(j,1)=y_j$ on one deterministic Alice table for every possible later $j$. Thus distinct words require disjoint successes, giving $p\le 2^{-k}$. An independent uniform table attains equality by requiring a match at every index and returning $A(j,0)$ on success.

Use the [ordinary Bell test reduction of Zhang and Cui, §2](https://github.com/DelicateNorman/pc-4369-feedback/blob/45f7e0283404c47f615bc596451771ec5b847501/submission/proof.md). Condition on the full preparation record before the external settings. The likelihood factors by copy along the prescribed path. Untouched copies retain their product law. If one laboratory finished a copy, only a local continuation is needed. If Bob has only entered a word, after success share independent fair signs $V_i$ for answers $V_i y_i^b,V_j$. Failure is local too. Fix these resources and the policy coins. Complete all unused calls by padding, then forget them at the end.

For a fixed Bob policy, prescribe success set $S$ and signs $z_S$. Replaying these answers determines his record including the effective label $L_h=(j_h,y_{h,j_h})$ at each $h\in S$. The target record mass on $n$ untouched copies is
$$
  m(S,z)=p^{|S|}(1-p)^{n-|S|}2^{-|S|}.
$$
Given this record, the Alice readings at any one setting per copy are independent with the laws above. These joint probabilities also fix each adaptive Alice path by using the settings on that path. The policy condition below must hold for every deterministic Bob list left after the preparation reduction, for each external setting. The simulation then averages over the preparation and coins.

## A test on the list of labels

Use the same prior for every external setting and policy. Alice shares independent fair signs $U_{hi},R_{hi}$ with Bob. Her answer is $U_{hi}R_{hi}^b$. For each copy Bob privately samples an independent bit $C_h$ of mean $2p$, for $0\le p\le1/2$. For any proposed label define
$$
 B_h(j,\xi)=
 \begin{cases}
 U_{hj} & C_h=1\text{ and }R_{hj}=\xi,\\
 0 & \text{otherwise}.
 \end{cases}
$$
Here zero codes the entire failure record. For a fixed label the joint probabilities of $B_h$ and an Alice answer are just the one-copy probabilities, including on rejection since no $U$ is used there.

**Insertion test.** Require the successful labels to be independent of their own sign, holding all other prescriptions fixed. The empty list passes. Otherwise choose a copy $h$. For **each** fixed table and coin at $h$, make a reduced list as follows.

1. Given any prescription on the other copies, add $h$ as successful with temporary sign $+1$ and read $L_h$.
2. Replace the temporary reply by $B_h(L_h)$, deleting $h$ from the success set if this is zero.
3. Read the original labels on the remaining successes for that resulting prescription. These are the reduced labels.

Require the reduced list to pass the same test for every such frozen choice. The choice of the next copy may depend on that choice. The reduced list need not be an executable sequential policy.

**Lemma.** Every list passing this test has an ordinary Bell simulation at $p\le1/2$.

Freeze just the table and coin at $h$. Simulate the reduced list by induction on the other independent tables. Insert the reply computed in steps 1–2 for the realized prescription. For any fixed prescription on the others its mass by induction is independent of the frozen data. For any fixed *full* record the Alice probability factors on the other copies are also independent of the frozen data among choices that insert this record, since step 3 uses exactly its labels. Thus the average over the frozen data only has to supply the probability of the inserted reply jointly with Alice's answer there. Step 1 reads a fixed label for that prescription on the others, without using the frozen table. The one-copy calculation supplies the factor, including the fair Alice answer when $h$ fails. This proves the joint law. The table prior is common to all policies, as required for Bell locality.

This differs from [Zhang and Cui's elimination, §3](https://github.com/OpenRSI-Foundation/physics-commons/issues/3280). Their pivot's sign cannot influence any other label. Here the inserted sign may change many labels. One must check the reduced list, since inserting a flag can cause an earlier label to depend on its own reply.

## A family with no bound on mutual influence

**Theorem.** Assign a baseline label to each copy. Choose any family of success sets at pairwise Hamming distance at least two. In each chosen set allow one designated copy's label to be an arbitrary function of all the other successful signs. Use baseline labels everywhere else. Every such list passes insertion, in any order.

Indeed compare prescriptions on $T$ and $T\cup\{h\}$, where $h\notin T$. If $h$ is the designated copy in the larger set, the other labels there are baseline. All labels in the smaller set are also baseline by the distance condition. Thus whichever flag is inserted, the other labels are unchanged. In every other case $h$ is tested at its baseline. Consequently the reduced list is exactly the restriction obtained by fixing $h$ to its **baseline** reply, even though its actual inserted reply may differ. Restricting to that slice preserves the distance condition on the remaining chosen sets. Fixing an argument of a designated label leaves an allowed function. Induction proves the result.

Choosing all odd sets permits $2^{n-1}$ independently designated cases. For sharpness include the one-copy tests with two opposite demands at a common index. In an ordinary local model, success for either setting requires that relative sign on the shared Alice table, so the success probabilities sum to at most one.

For a complete directed graph of sign influences, take $n\ge6$ copies numbered modulo $n$, two indices, positive words and baseline index 0. For each target $t$ choose two success sets, omitting exactly
$$
 \{t+1,t+2\}\qquad\text{or}\qquad\{t+3,t+5\}.
$$
All $2n$ sets are distinct, since the pairs have cyclic separation one or two and neither separation is antipodal. They all have size $n-2$. At target $t$ ask index 1 precisely when the product of the other successful signs is negative. Bob can obtain all flags first, ask those other questions, then ask the target. Every other copy is present in at least one of the two sets, so its sign can steer $t$. The [component argument](README.md) for two indices at $p=1/2$ would only cover components of size at most two. The present theorem also handles conflicting demands when the actual submitted words permit them. The sharp threshold concerns the full class, including the opposite one-copy demands. If all external settings use the very same positive words, one can arrange those parities on Alice’s table in advance and even allow success probability one.

[An alternative test](CYLINDERS.md) covers an executable five-copy example where no first insertion works.

## Checks and a failure control

Run `python3 -IBS insertion.py`. At $p=1/2$ start from the baseline replies. Insert copies in reverse order using steps 1–2. The restriction proved above justifies leaving the still frozen copies at their baseline replies during this calculation.

* Three copies have a directed cycle on two-success sets, with all other sets baseline. This is the cyclic obstruction to a first elimination pivot in Zhang and Cui §3. All 3,375 Alice product moments by Bob record agree over 4,096 tables.
* Four copies use all two-success sets and the four-success set. Bob submits words in order, using the first flag to reverse later demands at index 1. He can demand both signs there on copy 3. All 50,625 moments agree over 65,536 tables.

The checks include the identity and each of four possible Alice readings per copy. Products of their sign indicators expand into these moments, so the comparison covers the full tables.

For a control, change just the three singleton questions in the cycle to index 1. For any proposed first insertion $h$, let its predecessor alone be successful in the reduced list. With the frozen table matching at index 0 only, changing the predecessor's sign changes whether $h$ is inserted as successful and hence changes the predecessor's own label. The reduced list fails the test. Applying the same baseline shortcut anyway gives **all 27 Bob record counts right**. Yet among 128 tables giving Bob $(-1,0,-1)$, Alice at copy 2 and setting $(0,0)$ gets the forbidden $+1$ on 32. This exposes the error in that shortcut. The control tests this simulator only. It supplies no Bell inequality violation.

[Titov's later work](https://github.com/OpenRSI-Foundation/physics-commons/issues/4711) obtains large separation at any fixed finite copy budget with varying alphabets. Here the alphabets can stay fixed as the number of copies grows. The restriction is on policies. We do not settle the unrestricted all-copy question.
