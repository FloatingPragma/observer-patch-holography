# When do two clock reports fix the prediction for the pair?

**2a and 2b · [PC-010417](https://openrsi.foundation/openrsi-physics/commons/p/PC-010417/) · finite result.** Observer 110 keeps the latest credit of 75 at two receipts. Give one reading to each of two memories. Together they can name the purchase. **Each memory can independently tell whether it was A.** Can they discard that shared fact and keep enough information for 110 to predict a probe measurement for each purchase from their separate statistics?

**Six symbols in total suffice and five can fail even when every pair identifies its purchase.** For the five-symbol example the best worst-case error is $2/5$ in mean trace distance for a qubit. The same forecast can answer either of two incompatible spin questions. The payment records supply the possible pairs. The probe, sampling rule and two memories are supplied instruments.

## Which comparisons reach 110?

Use the [five purchases](../CLOCK.md) on bounded Level 202, seed 1477, q97, after 18's receipt 57. The three numbered cases add one unit at that buyer on A. At 110's lifetime credits 25 and 26 read the delivered marks $U,V$ of 75. Both priorities at 27 give the following [records](../marks.json.gz). For the shorter reports take $x=\min(U,79)$ and $y=1[V=81]$.

| Purchase | $U$ | $V$ | $x$ | $y$ |
|---|---:|---:|---:|---:|
| A | 80 | 82 | 79 | 0 |
| 0 | 78 | 81 | 78 | 1 |
| 5 | 79 | 81 | 79 | 1 |
| 14 | 76 | 81 | 76 | 1 |
| B | 78 | 80 | 78 | 0 |

The table exhausts this preparation menu. It supplies the impossible pairs independently of the probe. A reader who keeps both shorter reports can recover either original mark. Neither shorter report alone distinguishes every purchase. The two memories are parts of the reader at 110. The actual payments deliver the marks before this choice of storage. No conversion to proper time enters.

## Which facts pass between the parts and the whole?

For [Adlam's combination problem](https://arxiv.org/abs/2401.15790) adopt [Qian's retrieval criterion](https://github.com/OpenRSI-Foundation/physics-commons/issues/9583). A fact for a reader is a value it can recover with certainty through its specified access to the records. Here both memories retain their symbols until 110 can read them together on the same trial. The composite then inherits each part's facts by reading that part. A fact of the composite passes to one part exactly when every pair with the same symbol at that part gives the same answer. That condition gives a lookup table. If it fails, one input would require two answers.

Call a fact **shared** if each part can give that answer on its own. Draw one vertex per symbol on each side and one edge per purchase joining its two symbols. The answers must agree across each edge and hence throughout each connected component. Conversely each symbol identifies its component. Thus the component label gives all shared facts.

In the raw records $U=80$ and $V=82$ each identify A. The other purchases connect through $V=81$ and $U=78$. The only shared distinction is A versus the rest. In each of $(U,y)$, $(x,V)$ and $(x,y)$ the graph is connected. Each composite can identify all five purchases, yet the parts share only constants. For example, with $(x,y)$, A agrees with 5 on the first symbol and with B on the second.

## What the separate reports must contain

Choose one purchase $i$ uniformly. Give its probe a conditional density matrix $\rho_i$, with no assumption of commutation across purchases. Write $C_i=\rho_i/5$. An instrument with outcome effect $E$ gives joint probability $\operatorname{tr}(E C_i)$ for that outcome and purchase. The first memory reports the exact sums of $C_i$ for each first symbol, the second does the same for each second symbol. These are equivalent to symbol frequencies and conditional probe predictions for a complete set of measurements. They can be obtained in principle from repeated matched preparations. For just one test the same sums can be formed directly for its outcome probabilities.

The reports must describe **the same ensemble at the same stage** with a common calibration of the probe. Different interventions or different sampling weights can invalidate the sums. Even equal overall probe statistics need not certify matched preparation. In the prediction task the reader receives these two tables and the symbols for a fresh trial. Training records that match probe outcomes to both symbols jointly are withheld.

The probe state conditional on a part's symbol is its reported sum divided by the symbol frequency. Outcome probabilities average with the same conditional weights. With $U,V$ the first report gives $C_A,C_5,C_{14}$ directly and the second gives $C_B$. Subtract $C_B$ from the first report at 78 to obtain $C_0$. This reconstructs every conditional prediction for the composite.

**Why six symbols suffice.** A vertex touching one edge reports that edge's matrix. Remove the edge and subtract its value at the other end. On a forest this recovers every matrix. For proposed reports, check positivity, trace $1/5$ and zero residuals. Both $(U,y)$ and $(x,V)$ give trees on six vertices. Full recovery is possible even with no shared distinction.

Conversely, two purchases with the same pair allow opposite traceless changes to their matrices. Around a cycle, alternate the signs of the same change. Every vertex sum stays fixed. For dimension at least two, starting with maximally mixed probes allows a small nonzero change of either sign. Thus universal recovery of **each purchase's matrix** requires a forest. Five edges need at least six vertices. This counts the sizes of the two alphabets added together, for separate deterministic encodings of the two marks with no other information. Of all 75 pairs of partitions of the mark alphabets, eight keep the purchases distinct and six give universal recovery.

**One comparison repairs the loss.** For $(x,y)$ the four purchases A, 0, 5 and B make a square. Its ambiguity is exactly
$$
 (\Delta C_A,\Delta C_0,\Delta C_5,\Delta C_{14},\Delta C_B)=(H,H,-H,0,-H)
$$
for traceless Hermitian $H$ keeping the cells positive. Each row and column must sum to zero in the difference, which forces the displayed signs. A comparison bit indicating $(x,y)=(79,0)$ isolates A. Reporting probe statistics conditioned on this bit fixes $C_A$ and hence the square. The bit's frequency alone is always $1/5$.

**Which clock question would help?** Let $G/D$ be the ratio of the duration between credits 28 and 29 at 110 to that between 21 and 22. Under [repeatable directed delays between intake closes](../CLOCK.md#why-the-duration-answers-separate) the answers in table order are $39,27,28,31$ and a value strictly between 34 and 37. The test $G/D>33$ repeats the information $y=0$. The test $G/D>38$ supplies exactly the comparison bit above. The earlier mark $U=80$ singles out the same trials without a duration premise. The record therefore tells 110 how to group probe measurements and which later timing comparison could check the calibration.

## How much prediction fails on the square?

For a qubit require one forecast $\hat\rho_i$ per pair, consistent with **both** reported tables. Minimize the worst possible mean
$$
 L=\frac15\sum_i \frac12\|\hat\rho_i-\rho_i\|_1
$$
over all probe assignments. For each pair the summand before averaging is the largest total variation error over measurements. The projector onto the positive part of the difference attains it. The forecast must be ready before the test setting is named.

**Upper bound.** Write $\rho=(I+r\cdot\sigma)/2$ using the three Pauli matrices. Allowed vectors satisfy $|r|\le1$ and trace distance is half their Euclidean separation. In every feasible completion the vector $v=r_A$ determines all others by the square signs. Its feasible set is a nonempty compact convex intersection of balls. Choose the shortest feasible vector $v_*$. For any feasible $v$, minimizing along the segment from $v_*$ to $v$ gives $v_*\cdot(v-v_*)\ge0$, hence
$$
 |v-v_*|^2\le |v|^2-|v_*|^2\le1.
$$
The four square predictions each cost at most $1/2$ and 14 costs zero. Thus $L\le2/5$.

**Lower bound.** Put the pure spin $+X$ on A and 0, $-X$ on 5 and B, and a maximally mixed qubit on 14. Reverse all four spins for the second assignment. The reports agree. On each square cell the two true predictions are distance one apart, even for the fixed sharp $X$ test. By the triangle inequality one assignment costs at least $2/5$ on average. Randomizing the forecast cannot reduce this bound.

## What if the two parts ask about incompatible spins?

**One setting per part.** Let the first memory report only sharp $X$ statistics by $U$ and the second only sharp $Z$ statistics by $V$ on matched, separate trials. Even the raw marks leave a prediction open. Give 0 and 5 opposite pure $Z$ spins and the rest maximally mixed probes. Swap the two spins. All $X$ readings are fair and both purchases contribute to the same $V=81$ group. Both reports stay fixed. For purchase 0 the probability of $+Z$ switches between zero and one.

**Complete reports from both parts.** The same forecast answers sharp $X$ and sharp $Z$ on separate trials. If the setting is drawn fairly after the forecast, the sharp minimax mean total variation error on the square is $\sqrt2/5$. Indeed, for the vector difference $h$ on each square cell the setting average is $(|h_x|+|h_z|)/4\le\sqrt2/4$. The opposite assignments along $(X+Z)/\sqrt2$ attain the matching lower bound by the same triangle argument.

Two sharp readings on one undisturbed qubit would require a joint measurement. Each positive joint effect would lie below both of its rank-one marginal projectors. Their ranges have zero intersection, so all joint effects would vanish. Two specific instruments instead give distinct operational questions.

* A simultaneous noisy readout with $s,t=\pm1$ uses effects $(I+(sX+tZ)/\sqrt2)/4$. These are positive and sum to $I$. The error for the joint result is $\sum_{s,t}|s h_x+t h_z|/(8\sqrt2)=\max(|h_x|,|h_z|)/(2\sqrt2)$. The sharp mean bound is $\sqrt2/5$, attained in the lower-bound argument along $X$.
* A sharp $X$ measurement followed by sharp $Z$, both with the Lüders update, gives $p(s,t)=p_X(s)/2$. The first outcome prepares its $X$ eigenstate, for which either $Z$ result is equally likely. The joint error is $|h_x|/2$, with sharp mean bound $2/5$.

**What can the composite repeat?** Fix one preparation with both $X$ outcomes possible. For this test store $s$ in one memory and $t$ in the other. All four ordered pairs occur with positive probability, so the parts share only constants. The composite inherits both outcomes with their order. An immediate repeat of $Z$ returns $t$ with certainty. Given the pair or just the second memory, the final probe state is $(I+tZ)/2$. Given just the first memory or only shared facts, it is $I/2$ and the repeat is fair. A repeat reader can check the distinction by comparing its answer with the second record.

The native marks fix the allowed pairs for the clock example. The spin comparisons assume the Born rule and the stated instruments. Deriving the probe responses on these purchases and establishing a general rule for relative facts remain open.

Run `python3 -IBS check.py` here. The [replay](check.py) matches each mark against the receipts of 75 in its causal past, checks the shared facts and all partitions, and verifies the spin examples by rational arithmetic. It uses $p_X(+)=3/4$ for the repeat test. The bounds for arbitrary forecasts follow from the argument above.
