# The marked payee gives a directional test at fixed grant frequencies

Return to the original 1,536-admission comparison with each of the four individual funding frequencies held fixed. Its 17 admitted elementary settings have fixed conditional states in a common finite reconstruction. Suppose the final survey lets the region resolve the payee of the single marked payment from 229’s series. The five orthogonal answers have reference counts 576, 384, 384, 183 and 9 and comparison counts 568, 392, 380, 179 and 17, ordered by payees 51, 93, 103, 105 and 153. Their measured entropy gain exceeds 0.017767650360 nats. A richer reconstruction may retain further information inside any answer. The following guarantee allows the associated conditional states to have arbitrary finite ranks and to fail to commute.

Write the two populations of elementary setting $i$ as $a_i,b_i$. In each recorded sector $s$ put $r_s=\sum_{i\in s}\min(a_i,b_i)$ and $q_s=\sum_{i\in s}b_i$. Define $f(t)=t\ln t$ with $f(0)=0$. Eighteen counts move in total. Let the losing and gaining mean entropies $E_-,E_+$ be the conditional entropies of the elementary states averaged with weights $(a_i-b_i)_+/18$ and $(b_i-a_i)_+/18$, respectively. Then

$$
S_1-S_0\ \ge\ I-\frac{18}{1536}(E_- - E_+),\qquad
1536 I=\sum_{a_i>b_i}[f(a_i)-f(b_i)]+\sum_s[f(r_s)-f(q_s)] .
$$

For the late mark $I=0.01134020977$ nats. If the weighted losing entropy exceeds the weighted gaining entropy by at most one bit, the physical entropy of that reconstruction rises by more than **0.003217391250 nats**. If it also retains the measured first-window parity, the same one-bit budget leaves a gain exceeding **0.007715539581 nats**. The entropy budget applies to this weighted contrast; neither individual entropy needs to be small.

**Proof.** Use $F(X)=-\mathrm{Tr}(X\ln X)$ on unnormalized sector operators. With a fixed remainder $R$ and state $\rho_i$, removing $a_i-b_i>0$ copies increases $F$ by at least $F(b_i\rho_i)-F(a_i\rho_i)$. The [conditional-entropy argument for one removal](../MIXED.md) holds for every positive remainder, so it can be applied successively while the other components stay in place. What remains has trace $r_s$. Now add the increasing components with their positive weights. Concavity of normalized entropy gives an increase of $F$ of at least $f(r_s)-f(q_s)+\sum_{i\in s}(b_i-a_i)_+S(\rho_i)$. Add over the orthogonal sectors and divide by 1,536. The two full states have equal normalization. All bounds concern positive finite transfers.

For a control, give each losing elementary input a uniform three-bit auxiliary record in a private sector for that input. Pool the other inputs into a pure state separately for each observed answer. This still reproduces every retained answer and gives a *decrease* of the extended entropy on both instruments. [Exact interval and counterexample reader](weighted.py) · [Numerical check](weighted.json)

The mixed-ensemble one-bit tag answers a different question. The directional test here uses the two original matched cohorts, a specified positive observer signal and a bound on the remaining entropy difference. Inferring proper area still requires regional identification, a capacity budget and a volume comparison.
