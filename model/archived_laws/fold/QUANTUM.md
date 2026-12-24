# Which probabilities do Fold's records determine?

[Fold](README.md) · [Experiments](EXPERIMENTS.md) · [Lean proofs](lean/README.md) · [Scorecard](SCORECARD.md)

Observers 2 and 3 on the 20-home screen can ask whether two Z readings agree without learning either reading. They can then ask both inputs about X. If both were prepared at $+X$, their X signs must agree, whichever Z parity the observers received. Resolving the two Z signs separately and retaining only their product would give X agreement half the time. This distinction tests what the comparison preserves for the next observer.

**Result and scope.** For the registered local experiments, the ideal Fold rule gives Born probabilities and sharp Lüders conditioning, including for a parity with more than one way to obtain the same answer. The [programme](play.py) specifies how a recorded answer changes later predictions. A [conditional derivation](#which-assumptions-select-the-update) explains what would select that update. The [three OPH premises](../../../docs/BASIS.md#the-three-premises) alone do not supply the selection hypotheses. Fold is a candidate for the law.

The [probability theorem](#what-lean-proves) concerns the family of finite programmes with no fixed size bound. It relies on [approximating two disjoint events together](#joint-refinement-in-the-limit) with just [four question axes](#four-question-axes). A particular seeded run checks the records on that run.

## The local comparison

At seam $(6,0)$, the two authors receive a pair of calibrated pulse words. They count one nonempty addition on each local record per question. Observers 10 and 13 have the corresponding address at 80 homes. The input positions, called tips, belong to one instrument. These serial readings establish neither independent measurements at separated sites nor physical elapsed time.

Each initial tip has a supplied rational unit direction. A word such as $XIZ$ denotes the product of ordinary X and Z signs on the first and third tips. The identity I skips a tip. Write $m(W)$ for the mean of the product on preparations with a given earlier record. Initially the means factor into the directional components of the tips. The code keeps these real numbers in a table. They are predictions for tests, with the observer's clock advancing only on delivery.

The controller registers a finite tree of questions before any draw. It can use earlier delivered signs from that tree. Keep the script, independent auxiliary tips and fresh draws independent of the unknown preparation. A blind continuation has no access to the input label, private offers, rejected draws, precision or timing. A copied sign is the same outcome wherever an observer receives it. At the blank exposure there is no measurement. The probability argument uses the calibrated exposure where both signs are distinguishable.

### Why the next sign has the claimed probability

For a question along $d$ on the first queried tip, [`vector`](play.py) forms a three-vector $r$ before using $d$. For a pair it contracts the two-tip correlation table with the other axis. The sign mean must be $r\cdot d$ if the comparison is to read the stated moment. Here is the calculation for [`compete`](law.py).

With ideal independent fair bits each accepted point is uniform in the unit ball by rejection from a cube. Its direction is uniform on the sphere. The code refines dyadic cubes until the required signs and strict inequalities are certain. Sphere boundaries, projection zeros, ties and exact threshold equalities have probability zero. Thus refinement terminates almost surely. Seeded runs provide reproducible examples of the algorithm.

For $r\ne0$ rank two independent unit directions by absolute projection onto $\hat r=r/\|r\|$. Each score is uniform on $[0,1]$. Conditional on the higher score and the winning direction, the lower score divided by the higher is uniform. The contest keeps the winner when this ratio is below $\|r\|$. It compares the signs of the winning projections onto $\hat r$ and $d$. Otherwise it returns the loser's sign along $d$, fair by reversal symmetry. At $r=0$ it always uses the fair branch.

The winning direction has density $2|\hat r\cdot u|$ relative to uniform spherical probability $\mu$, since the other score must be smaller. The mean on retention is

$$2\int (\hat r\cdot u)\,\mathrm{sign}(d\cdot u)\,d\mu(u)=\hat r\cdot d.$$

The integral vector is parallel to $d$ and the mean absolute projection is $1/2$. Including erasures gives $p_s=(1+s\,r\cdot d)/2$ for sign $s=\pm1$. The [matrix calculation](#sharp-answers-and-memory) proves $\|r\|\le1$ throughout the registered rule.

**Why restrict feedback?** Suppose a different controller could inspect both private directions before its second question. Ask Z first. Let $D$ mean that both directions have positive X and Z components, an event of probability $p=1/16$. On $D$ repeat Z, otherwise ask $-Z$. For each of $X,Z,W=(3X+4Z)/5$ the two answers are both positive exactly on $D$. Their negatives never give two positives. The equal mixture of $\pm X$ and the mixture of $W,-X,-Z$ in proportions $5:3:4$ have identical zero mean. Yet their two-positive probabilities would be $p/2$ and $5p/12$. This alternative would invalidate the single-tip probability representation. Fold's registered tree cannot use $D$.

### What the programme retains

In proper local frames taking the queried axes to Z, call the comparison $P=Z$ or $ZZ$. For a single tip use the pair $(U,V)=(I,Z)$ with $k=1$. For two tips [`after`](play.py) uses these four pairs.

| $U$ | $V$ | $k$ |
|---|---|---:|
| $II$ | $ZZ$ | $1$ |
| $ZI$ | $IZ$ | $1$ |
| $XX$ | $YY$ | $-1$ |
| $XY$ | $YX$ | $1$ |

Append the same arbitrary test on untouched tips to each side. On a branch of positive probability the update is

$$2p_s m_s(U)=m(U)+ks\,m(V),\qquad m_s(V)=ks\,m_s(U),\qquad 2p_s=1+s\,m(P).$$

Other words have a single transverse letter X or Y among the queried tips. They acquire mean zero. The programme transforms back to the original axes. The minus sign on the third row is a substantive choice. The next argument explains how to test its necessity.

## Which assumptions select the update?

Consider alternative rules on the same finite experiments. Keep calibrated product preparations, ordinary local sign probabilities and their mixtures. A comparison has the mean of the corresponding product and repeats its answer with certainty. Require consistent marginals and order independence on disjoint roles, including a comparison interchanged with readings of untouched tips. Use common right-handed detector frames across roles, including signed half turns and the change $(X,Y,Z)\mapsto(Y,-X,Z)$. This calibration goes beyond permuting the twelve ports.

Impose two further criteria on the whole family, including reachable spectator-conditioned preparations. A spectator is a tip outside the operation being tested.

1. **Minimum predictive rank.** For each number $n$ of unknown tips form an array with preparations as rows and probabilities of complete blind future events as columns. Include normalization. Minimize the real rank, the maximum number of linearly independent columns on finite panels, simultaneously for every $n$.
2. **Least disturbance.** Among those rules minimize the worst absolute change of an ordinary product mean when a comparison is made and its answer ignored. Compare all histories in frames aligned with the question, excluding the single-transverse words whose loss is forced below.

The [construction below](#sharp-answers-and-memory) attains both bounds. These criteria restrict observable predictions. They give no bound on the bits in a simulator.

**Rank.** The four input poles $+X,-X,+Y,+Z$ give independent rows $(1,x_X,x_Y,x_Z)$. Products give rank at least $4^n$. At equality the word means span every blind test probability. Hence every such statistic is linear in the table, including its constant entry. Its values on spanning product inputs determine it on all allowed histories. This also extends multilinearity in the local test axes from products to every preparation. A later test that distinguishes two preparations with identical tables would refute this rank choice.

**Certainty.** If $ZZ=s$ is certain, condition on the other Z sign and any spectator signs. The remaining Z sign is fixed. Positivity for all rational unit directions bounds its local response vector by one by density. Its X and Y components therefore vanish. Averaging proves the single-transverse assertion, also when the other Z is omitted. The same reasoning applies to a single Z. Zero change is attainable on every other word, so the least-disturbance criterion preserves them all in the unread average. A certain repeated test then preserves the entire table.

**Crossing sign.** Let $f$ be the mean product of the two successive answers to ZZ and XX. On products $x,y$ the individual means are $x_z y_z$ and $x_x y_x$. At $x=\pm Z$, positivity of the two-sign distribution gives $|f|\le1-|y_z|$. An affine function of $y$ with this bound vanishes. Both poles give zero, and a transverse linear slope would exceed the quadratic bound near a pole. At $x=\pm X$ use the bound $1-|y_x|$. Interchange the tips to get the same exclusions for $y$. Only $f=c\,m(YY)$ survives, with $|c|\le1$ by testing Y poles. On a branch certain of $ZZ=s$ this gives $s\,m(XX)=c\,m(YY)$.

Prepare three $+X$ tips. Ask $Z_AZ_B$ and $Z_BZ_C$. If either sign is negative, turn that outer tip's chart by a half turn about X. All three Z signs agree in the corrected frames. The first parity and the original positive XXX product survive because the unread average preserves a certain sign on every nonzero branch. Read X on any spectator with result $r$. The other pair has $ZZ=1$ and $XX=r$. Hence $r=c\,m(YY\mid r)$, forcing $|c|=1$ and

$$m(YYX)=m(YXY)=m(XYY)=c.$$

For $d_\pm=(3X\pm4Y)/5$ the average of the two three-sign product means at these common directions is $(27+144c)/125$. The positive convention gives $171/125>1$. Thus $c=-1$, predicting an average of $-117/125$. This inference uses the same convention on all pairs. Reflecting one tip's Y labels in a two-tip experiment can reverse the sign.

The certain-branch identity gives the third table row. Turning the second chart to $(Y,-X,Z)$ gives the fourth. The first two follow by multiplying ordinary Z signs. Conditioning on spectator readings extends all four relations to their corresponding words. Solving the two unread-average equations for each pair gives exactly the displayed update.

## Sharp answers and memory

Here is a direct check of the specified rule, independent of the argument for selecting it. Represent X, Y and Z by the Pauli matrices, so $XY=iZ$ and its cyclic permutations hold. Interpret a word as a tensor product. The real span of the $4^n$ words is the space of Hermitian matrices on $n$ two-dimensional factors. Extend $m$ linearly on this space. Initially it is positive and normalized. Indeed the product means are represented by the tensor product of the positive matrices $(I+x\cdot\sigma)/2$ for the prepared directions $x$, where $\sigma=(X,Y,Z)$.

The comparison matrix $P$ satisfies $P^2=I$. Write $\Pi_s=(I+sP)/2$. In the aligned frame, a word $W$ with one transverse letter anticommutes with $P$. All other words commute. Therefore

$$2\Pi_s W\Pi_s =
\begin{cases}
0 & PW=-WP,\\
W+sPW & PW=WP.
\end{cases}$$

In each row of the table $PU=kV$. In particular $(ZZ)(XX)=-YY$. The identity gives exactly the numerators in [`after`](play.py), including every spectator word. Changing back to the original axes preserves the calculation. It follows that

$$p_s=m(\Pi_s),\qquad p_s m_s(W)=m(\Pi_s W\Pi_s).$$

This proves positivity by induction and gives $|m(P)|\le1$ for any direction, hence $\|r\|\le1$. It also exhibits a feasible family for the rank and disturbance argument. Disjoint operators commute. Summing over the two signs preserves every commuting word. Complete future probabilities are linear in the input table, as shown below, giving rank at most $4^n$.

On matrices the unnormalized branch is $\rho\mapsto\Pi_s\rho\Pi_s$. It has one Kraus operator $\Pi_s$, so it is completely positive, has effect $\Pi_s$ and fixes every input supported on that outcome. This includes superpositions inside a degenerate parity sector. These are the hypotheses of the [sharp selection theorem](../../../Lean/EventAlgebra/InstrumentSelectionByCertainStates.lean#L430). For the opening example, $XX$ survives the unread $ZZ$ comparison. Its mean starts at one, so it stays one on both branches. Resolving Z on each individual tip instead sets both local transverse responses to zero and destroys that product.

## Complete records

For a fixed preparation and finite programme, give each complete string of delivered signs its probability from the successive contests. Include every branch. A string of zero weight contributes zero without requiring a subsequent conditional state. Separately, let $K_h$ be the product of the selected projections along history $h$, with each successive projection multiplying on the left. The matrix for that string is $K_h^\dagger K_h$. The matrices sum to identity by summing the two children at each fork. If the programme supplies independent pure helpers, restrict these matrices to the input by the isometry $J$ that attaches the helpers. The effect of a recorded event $S$ is

$$E_S=\sum_{h\in S}J^\dagger K_h^\dagger K_hJ.$$

An effect is a positive matrix bounded above by identity. The calculation is independent of the unknown preparation. Multiplying the conditional probabilities cancels the successive normalizations, giving $w(S)=m(E_S)$ on the input. The same proof works after any positive earlier history by using its conditional functional. Two consequences connect the construction to the record theorems.

* Equivalent effects give equal probabilities across programmes, the condition O1 of the [event-algebra paper](../../../extra/machine_checked_finite_event_algebras.tex#L321).
* $|w(S)-w(T)|\le\|E_S-E_T\|$ in operator norm, since $m$ is positive and $m(I)=1$. This gives the common limit required by `Stable` in [DenseRecords.lean](lean/DenseRecords.lean).

**A finite joint test.** Prepare helper B along $(3,0,4)/5$. On inputs A,C record $s,t,u$ by asking $Z_AZ_B$, then $X_B$, then $tX_AX_C$. The last axis uses the second delivered sign. Write $a=4/5,\ b=3/5$.

| Complete event | Effect on A,C | Probability on $+X,+X$ |
|---|---|---|
| $s=+1$ | $(I+a ZI)/2$ | $1/2$ |
| $s=-1,\ u=+1$ | $(I-a ZI+b XX)/4$ | $2/5$ |
| $s=-1,\ u=-1$ | $(I-a ZI-b XX)/4$ | $1/10$ |

For $s=-1$ the first two readings weight A's Z alternatives by $t\sqrt{(1-a)/2}$ and $\sqrt{(1+a)/2}$, both divided by $\sqrt2$. The final setting compensates the relative sign. Summing over $t$ gives the two lower rows. The first two effects do not commute, yet the events are disjoint in a single record. Omitting the correction changes the second probability to $1/4$.

### A crossed comparison and an untouched tip

Start helper B at X sign $b$. Ask $Z_AZ_B,X_BX_C,Z_B$, with answers $s,t,u$. Write $[s]=1$ for a negative sign and zero otherwise. On Z basis bits $i,j$ the first answer selects helper bit $i\oplus[s]$. The second comparison either flips B and C together or leaves both alone. The last answer selects flip bit $i\oplus[s]\oplus[u]$. The branch coefficient is $b^{i\oplus[s]}t^{i\oplus[s]\oplus[u]}/\sqrt8$. Thus on the outer roles the operation, up to global phase, is

$$Z_A^{[bt]}X_C^{[su]}\,\mathrm{CNOT}_{A\to C}/\sqrt8.$$

The controlled flip sends $(i,j)$ to $(i,i\oplus j)$. All eight answers are equiprobable. The known extra half turns can be tracked by correcting later axes. The formula holds with arbitrary spectator vectors multiplying the basis components, so it applies to correlated inputs prepared by earlier comparisons. The helper is a separate Z pole and can be reused.

**A check on the Y sign.** Write $G$ for this corrected service. On X poles with signs $(a,c)$ its X answers are $(ac,c)$. On Z poles its Z answers are $(a,ac)$. Consider a blind detector for the event that the first output's X sign and the second output's Z sign are both negative. Denote the probability by $f$. Let $D_i^\pm$ be the balanced mixture of two pole inputs along axis $i$ with sign product $\pm1$. For $i=X,Z$ the two truth tables and fairness perpendicular to a certain pole give $f(D_i^+)=0,\ f(D_i^-)=1/2$.

For this detector assume equal rates on mixtures with zero singles and all nine pair means zero. The minimum-rank hypothesis implies this restricted equivalence. The common rate is $1/4$ by mixing $D_X^+$ and $D_X^-$ equally. Take a pair $T$ with certain positive XX and ZZ. The two certainties force zero singles and off-diagonal correlations by conditioning on one pole at a time. Write $w=m(YY)$. Mix $T,D_X^-,D_Z^-$ with unit weights and $D_Y^{-\mathrm{sign}(w)}$ with weight $|w|$, omitting the last term at zero. The table vanishes. Therefore

$$f(T)+|w|f(D_Y^{-\mathrm{sign}(w)})+(1-|w|)/4=0.$$

Every term is nonnegative, so $|w|=1$. Since $f(D_Y^+)+f(D_Y^-)=1/2$, only one sign of $w$ works for all such pairs accepted by the same detector.

One can generate the three-tip sign test with this service. With first input $aX$, the product of the X answers is $a$ for either X pole on C. By blind affinity, averaging over C's two Z poles gives the same certainty. Each pole must have that result. Interchange roles and axes to obtain the Z product. Thus $G(+X,+Z)$ prepares an aligned pair on A,D. Attach $+Z$ at C and apply $G(A,C)$. Reading D first along Z gives three identical Z signs. Reading it along X gives $X'_A X'_C=X_D$. By spectator interchange these statements refer to the same preparation. Condition any one of the three outputs on X sign $r$. The other two have $ZZ=1,XX=r$. Turn one chart by $(r,r,1)$ and apply the detector result. Hence $YY=rw$ in conditional mean. The two tilted readings above force $w=-1$.

For a second test, keep A,D aligned and set C to $cX$ instead. Then $X'_A X_D=c$ and $Z'_A Z_D=1$ by spectator interchange and the truth tables extended by the same pole averaging. Turning A's chart by $(c,c,1)$ gives $m(Y'_A Y_D)=cw$. Reading D along Y first therefore forces the free Y response on A to be multiplied by $c$. The other direction at fixed $aZ$ follows by exchanging roles and the X and Z axes. A reflection of the free Y sign would preserve both original truth tables and fail this test.

For example, the calibrated Fold detector gives $f(D_Y^-)=1/2$. The reflected output would give $w=+1$ in the aligned chart. Its proposed zero mixture would then have probability at least $3/8$ from the three pole mixtures alone, exceeding the required $1/4$.

These [exact tests](test_quantum.py) reuse the single-seam service on correlated outputs. The [two-seam programme](relay.py) has a separate, limited continuation. With B initially $+X$, the two last releases on B along X and C along Z read the corrected output parities XX and ZZ. Their product corresponds to $-YY$. Thus the both-negative event has weight $(1-m(XX)-m(ZZ)-m(YY))/4$ on that output table. This one joint detector does not establish arbitrary subsequent crossings or spectator interchange across seams.

## Four question axes

The following construction allows arbitrary finite lengths. Each requested accuracy uses a finite tree. It consumes one reusable scratch tip, even when the input has correlations with other tips. The four question axes are
$$X,\quad Z,\quad U=(1,2,2)/3,\quad V=(2,1,-2)/3.$$
A negative sign on an axis exchanges outcome labels. This restricts the questions the observer asks. It leaves the ideal spherical supply inside the contest unchanged. The selection argument above uses a richer calibration family.

**A random half turn with a known answer.** Take $(P,Q)$ from $(Z,X),(X,Z),(U,V)$. The axes in each pair are perpendicular. Read Q on the scratch, obtaining sign $b$. Ask the P parity of data and scratch, recording $s$, then Q on the old data, recording $t$. Use the scratch as the surviving data and the old data as the next scratch. In the basis with P diagonal and Q exchanging the two basis vectors, an input bit $i$ selects scratch bit $i\oplus[s]$. Its coefficient becomes $b^{i\oplus[s]}t^i/2$. The normalized transfer is
$$Q^{[s]} P^{[bt]}$$
up to a global phase. Both $s,t$ are fair and independent conditional on the past and $b$. The discarded tip factors as the signed Q pole $t$. This proves the transfer even when the input coefficients are vectors on other tips. The [reference test](test_quantum.py) checks the correlations with an untouched tip and the factorization of the spent role.

**A bounded number of attempts.** Up to phase, the four possible transfers form the group $I,P,Q,QP$. Multiplying a previous product by a fresh uniform member gives another uniform member. To implement the half turn P, stop when the accumulated product is P or after $K$ attempts. Give every block one reset and $2K$ question slots. Pad a success with repeated Q readings on the discarded tip. Keep every miss, including the pulse history. Its probability is $(3/4)^K$. Follow a failed block with a fixed completion if needed. For each controlled flip, reserve two such blocks to remove its possible Z and X corrections. Pad an unused block on the scratch. This keeps every later question on the four axes. Decisions about which role carries the data are functions of delivered signs.

**All one-tip rotations in the closure.** Products of half turns about X,U and Z,U give rotations around nonparallel axes with angles $2\arccos(1/3)$ and $2\arccos(2/3)$. Neither is a rational multiple of $\pi$. Otherwise twice the cosine of the half angle would be a rational algebraic integer, since it is the sum of a root of unity and its inverse. The values $2/3,4/3$ are nonintegral. Powers are dense in each circle. Conjugating one axis by a quarter turn around the other gives a third independent direction in the closure. Products of rotations along the three independent directions have surjective derivative at the identity, so the closed subgroup contains a neighbourhood. Connectedness gives every rotation. A unitary lift is needed only up to global phase.

## Joint refinement in the limit

Two effects $E,F$ on the unknown tips can be disjoint parts of one measurement only if $E+F\le I$. For any such pair, attach two label tips prepared at $+Z$. The map

$$\psi\longmapsto
  \sqrt E\,\psi\otimes|00\rangle
  +\sqrt F\,\psi\otimes|01\rangle
  +\sqrt{I-E-F}\,\psi\otimes|10\rangle$$

preserves inner products, so it extends to a unitary on the data and labels, with both labels initially zero. The square roots specify a target for approximation. The executable uses only the registered questions.

To see why controlled flips and local rotations suffice, write the desired finite unitary as $e^{iH}$ for a Hermitian $H$ by choosing phases of its eigenvalues. Expand $H$ in Pauli words. Discard its scalar term as a global phase. On any chosen nonempty support, controlled flips into one target followed by a Z rotation and the inverse flips exponentiate the Z product there. Local changes of axis give every Pauli word. For a fixed sum $H=\sum_j H_j$, the product of $e^{iH_j/m}$ agrees with $e^{iH/m}$ through first order in $1/m$. Repeating $m$ times bounds the accumulated error by $O(1/m)$ in operator norm. Approximate each local rotation closely enough that their errors sum within the chosen budget.

Choose a word with operator error at most $\delta$ in the absence of misses. Read both labels along Z. Score $00$ as the first event and $01$ as the second. **Keep both $10$ and $11$ in the remainder**, including any unintended fourth label. Give each missed history a prescribed score, for example the remainder. For any union of labels with projection $\Pi$, the norm difference between the two conjugates of $\Pi$ is at most $2\delta$ by expanding the difference. Restriction to the initial helpers preserves this bound. The successful corrected branches implement the same logical word. With $L$ half-turn blocks including corrections, the probability of any miss is at most $L(3/4)^K$ by the union bound, uniformly over preparations. The total effect error for either event or the union is at most

$$2\delta+L(3/4)^K.$$

This follows in operator norm because the probability bound holds for all unit input vectors in the matrix representation. Choose the word first, fixing $L$, then increase $K$. Two input tips need five tips altogether, counting the labels and scratch. This is a density result. Script lengths and controller tables may be large.

## What Lean proves

The [exact O2 hypothesis](../../../Lean/EventAlgebra/OperationalBornBridge.lean#L122) asks for exact disjoint implementations of every compatible pair. Rational finite scripts cannot meet it. For instance, every sign history from rational tips has rational probability by the update and the contest mean. The scalar effect $I/\sqrt2$ would give an irrational probability. A finite list of successful tests would also leave the general approximation claim unproved.

The [dense record theorem](lean/DenseRecords.lean) uses a different implication. For the complete weights and positive effects above, the error estimate gives `DensePairs` by taking tolerances tending to zero. Both events come from the same programme at each accuracy. The norm bound in [Complete records](#complete-records) gives `Stable` on every converging sequence. In finite dimension operator-norm convergence and entrywise convergence agree.

Under these hypotheses, `EventAlgebra.DenseRecords.unique_record_born` proves there is exactly one density matrix $\rho$ with

$$w(S)=\operatorname{Re}\operatorname{Tr}(\rho E_S)$$

for every registered event. The argument passes disjoint unions to the limit and applies the [finite Busch–Gleason theorem](../../../Lean/EventAlgebra/FiniteBuschGleason.lean#L1133). The [Lean check](lean/README.md) verifies this implication. The identification of Fold with its hypotheses, the selection argument and the approximation construction are written proofs. The [experiments](EXPERIMENTS.md) test specific delivered readings. None of these steps selects a source of gravity, identifies a propagating quantum field or establishes independent spatially separated choices on this law.
