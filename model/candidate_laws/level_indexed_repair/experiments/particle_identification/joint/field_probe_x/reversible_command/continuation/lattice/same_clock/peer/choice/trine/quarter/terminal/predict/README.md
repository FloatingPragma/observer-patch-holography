# A prediction for the last observer

**2a and 2b · One receipt after the junction.** On the [three-pair apparatus](../../README.md), use the first three receipts at the junction on settings Z, L and M. At a different setting, N, calibrate the terminal on two reference preparations. How often will its first receipt carry mask 5 on the two T preparations?

| Junction | Terminal | Calibration on N+, N− | Predicted on T+, T− | Recorded on T+, T− |
|---|---|---|---|---|
| 1028 on Level 4 | 1024 | 8/32, 0/32 | 1/64, 15/64 | 1/64, 15/64 |
| 32674306 on both bounded Level 202 placements | 32674308 | 8/32, 0/32 | 1/64, 15/64 | 1/64, 15/64 |

Each entry is a separate census on copies. The two readers use only their own receipt order. The terminal receives the junction's outgoing union via a [return relay](../README.md). This is a retrospective holdout on the [same archive](../../books.json.gz). The prediction uses a positive matrix model and a common density for indistinguishable mixtures. It requires no formula for how the terminal collects signs. A change in the preparation weights defeats it while preserving even the full exterior records on the three input settings.

## The junction data

Use straight writing. Each row gives the mean sign product on the positive preparation. The negative preparation reverses every sign mean. The detector settings Z, L, M, N have indices 0, 1, 4, 7.

| Source | Z | L | M |
|---|---:|---:|---:|
| Z | 1 | −1/2 | −1/2 |
| R | −1/2 | −1/2 | 1/4 |
| N | −1/2 | 1/4 | −1/2 |
| T | 1/4 | 1/4 | 5/8 |

Each balanced pair of preparations gives the same distribution of all exterior books at every setting. The [access argument](../../PROOF.md#what-can-reach-the-readers) excludes private writing records and repeating a hidden draw. Equalities concern these readers only.

Already rows Z and N and columns Z and M give a witness. Denote the entries by $C_{ij}$. The combination $C_{ZZ}-C_{ZM}-C_{NZ}-C_{NM}$ is **5/2**. A classical model assigning the same hidden distribution to both balanced preparations gives at most two. Indeed the two conditional mean responses $z,m$ lie in $[-1,1]$, so even optimizing each source sign separately gives $|z-m|+|z+m|\le 2$. If the distributions differ by total variation $\delta$, the bound rises to $2+2\delta$ since the second absolute value lies in $[0,2]$. The [actual private instructions](../../device.py) allow different hidden distributions.

## Why the calibration suffices

Assume density matrices, trace probabilities, fixed effects and a common balanced density $\Omega$ on its support. Write each pair as $\rho_{i,\pm}=\sqrt\Omega(I\pm B_i)\sqrt\Omega$ and denote the signed tests by $Z,L,M$. Each of these source and test operators is a Hermitian contraction. Entries are their real inner products

$$
\langle B,A\rangle=\operatorname{tr}(\sqrt\Omega B\sqrt\Omega A).
$$

The squared norm of $A$ is $\operatorname{tr}(\Omega A^2)-\|[\sqrt\Omega,A]\|_{\rm HS}^2/2\le1$. Equality forces $A^2=I$ and $[A,\Omega]=0$.

1. The unit entry identifies $B_Z=Z$. The three vectors $Z,L,B_R$ have pairwise products $-1/2$. Their sum has squared norm at most zero. Hence all have norm one and $B_R=-Z-L$. Likewise $B_N=-Z-M$.
2. Define $X=(2L+Z)/\sqrt3$ and $Y=(2M+Z)/\sqrt3$. Squaring the two identities gives $X^2=Y^2=I$ and both anticommute with $Z$. The R,M entry gives $\langle L,M\rangle=1/4$, so $Z,X,Y$ are orthonormal.
3. The T row gives components $(1/4,\sqrt3/4,\sqrt3/2)$ along those directions. Their squared lengths sum to one. Consequently $B_T$ equals that linear combination and squares to identity. Its square is $I+3(XY+YX)/8$, forcing $XY+YX=0$. Thus $\{B_T,B_N\}=-7I/4$.
4. Write $P=(I+B_N)/2$. The terminal effect $E$ has zero probability on N−. Positivity and faithfulness on the support force $E=PEP$. N+ fixes $\operatorname{tr}(\Omega E)=1/8$. Compressing the anticommutator gives $PB_TP=-7P/8$. Therefore the two predicted fractions are $(1\mp7/8)/8$, even if $E$ varies within the positive subspace.

## Two controls on the same archived trials

* **Exchange two tickets.** Exchange one $(v,t)=(7,7)$ on T+ with $(7,1)$ on T−, where $v$ is the split and $t$ encodes the three initial minus signs. Both $t$ values have odd bit count. The initial products are both negative. The splits are identical, so every question gives the same product on the exchanged tickets in both gate orders. At N the two selected sign triples are all positive versus one positive and two negative. Only the first sends mask 5. The resulting T fractions are **0/64 and 16/64**. The pooled tickets are unchanged.
* **Keep the training records fixed as well.** Double both T censuses. In split order $1,2,5,6,7$ adjust each occupied ticket count by $(1,-1,-1,-1,2)$ times the initial sign of the second pair. At split 7 apply this only to odd $t$ parity on T+ and even parity on T−. All counts remain nonnegative. Now the full exterior distributions agree separately on each T pole for six straight settings including Z, L and M. Only 5 and N change. The terminal fractions become **0/128 and 32/128**.

Both controls preserve every junction product frequency and all balanced exterior distributions at all eight settings in both gate orders. Neither changes the N calibration. The second also preserves every exterior record frequency used to make the prediction. This separates the positive model's prediction from what those input records alone guarantee. Repair still admits the controls. The original orientation weights and the restriction to a common positive description remain physical premises.

[Four junction settings](agreement/README.md) determine the terminal frequency without a positive matrix assumption. The new comparison uses the branch signs and a second gate order on copies with the same writer weights.

## Replay

Run **python3 -IBS read.py** for the [replay](read.py) and **python3 -IBS test_predict.py** for the [regression tests](test_predict.py). The replay audits the 3,072 original trials, then compares exact weighted counts. No new native runs enter these controls.
