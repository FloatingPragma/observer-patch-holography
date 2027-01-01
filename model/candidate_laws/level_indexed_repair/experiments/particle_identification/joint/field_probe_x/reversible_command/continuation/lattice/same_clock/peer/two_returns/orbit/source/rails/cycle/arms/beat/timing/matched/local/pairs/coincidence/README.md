# What can P learn from the fourth receipt?

**2a and 2b · Level 2 and bounded Level 202.** P (observer 0) listens to H. Two paid exchanges take place before anyone chooses the question. At the same cost, P can ask which side the second exchange used, or whether the two exchanges used the same side. Changing the first exchange keeps the first answer fixed and reverses the second. A third question recovers the missing information about the preparation. **Four ordinary alternatives explain the whole comparison.**

[Controls](books.json.gz) · [First three settings](probes.json.gz) · [Two further settings](separate.json.gz) · [Independent reader](check.py)

## Read one date

Name the two sides C and D. Write 1 for C and 0 for D. The laboratory selects the side $x$ of the first exchange and the side $y$ of the second. It then chooses a five-payment instruction on a fresh copy of that preparation. P stays registered with H throughout. P reads H’s receipt count on the second direct payment from H, which is P’s fourth receipt.

| Question | 00 | 01 | 10 | 11 |
|---|---:|---:|---:|---:|
| Y · Was the second exchange on C? | 4 | 5 | 4 | 5 |
| E · Were both on the same side? | 5 | 4 | 4 | 5 |
| N · Was the second on D? | 5 | 4 | 5 | 4 |
| J · Were both on C? | 4 | 4 | 4 | 5 |
| K · Were both on D? | 5 | 4 | 4 | 4 |

H’s first and third direct dates are 3 and 7. Only P’s fourth date changes in P’s entire sequence of H reports. P’s ordinary book agrees through settlement. The report **from** H matters. H’s own book can distinguish 00 and 11 under E.

Two comparisons are worth separating.

* Use 00 and 11 once each, then 01 and 10 once each. Both individual side counts and both Y distributions match. E gives two 5s in the first pair and two 4s in the second. This is a genuine reading of the relation between the two choices.
* Instead compare 00 and 01 against 10 and 11, with equal weights within each pair. Every single choice among Y, E and N gives P the same distribution of complete records for both preparations. **J separates them** with zero versus one 5 in two trials. It takes the same five payments and the same registration. The apparent equivalence depended on the available operations.

## An exact calibration within this family

Write $Y,E,J,K$ for the fractions of 5s on repetitions with the same preparation weights, or their probabilities under a common mixture. Subtract 4 from each individual date to obtain the indicator. The first three independent readings give

$$
(p_{00},p_{01},p_{10},p_{11})=(E-J,\ Y-J,\ 1-E-Y+J,\ J).
$$

**Predict $K=E-J$ using only the E and J books.** The identity holds separately on each of the four preparations in each of eight configurations. With finite independent samples the identity is for expected frequencies. Errors in E and J contribute at most the sum of their absolute errors to the forecast. The laboratory supplies any mixing weights. Y, E and N were run first. The J and K answers were predicted from the local payments and tested together. K is a separate check of the identity, with no fitted coefficient.

There is also a separate test of purchasing power. Mark the entries just before H’s first, second and third payments to P on H’s own book. At each mark on a separate copy let H alone pay to refusal. The reader independently locates those marks and checks the three counts. For opening allowance $F$ and date $4+b$, H can pay $F+3, F+1+b, F+1$ further jobs. At the middle stop H has spent three and received $4+b$. Thus **the same $E-J$ predicts the chance that H can pay job $F+2$ at the middle stop under K**. This counts actual payments. Their energy price and the duration between receipts remain open.

For a fixed opening and service rule, two mixtures of these four preparations agree under every fixed later experiment if and only if they agree on Y, E and J. Necessity follows by choosing those three experiments. For sufficiency the weights above coincide, so averaging any common conditional response over the four choices gives the same result. This assumes no change in the conditional preparations, schedules or information passed to the laboratory. It makes no claim about other possible sources. Three binary probabilities are minimal among linear tests on arbitrary mixtures of four labels, since the normalized weights have three independent variations.

## Why this does not establish a quantum phase

Y and E together separate every pair of point preparations with certainty, using different copies. If all preparation information passes through a common memory before the instruction is chosen, the memory needs four perfectly distinguishable alternatives. For quantum states, a yes/no effect with certain opposite answers puts the two supports in its orthogonal eigenvalue-one and eigenvalue-zero spaces. Apply this argument pairwise. At least four dimensions are necessary, and a diagonal four-state register suffices for this table. This counts the whole information channel under that assumption. It assigns no dimension to an individual home.

One can see how misleading the restricted equivalence would be. Suppose one imposed $\rho_{00}+\rho_{01}=\rho_{10}+\rho_{11}$ on normalized states, because P could only ask Y, E and N. Let $A,B$ be Hermitian contractions for Y and E with answers scored as signs. Let $s=2y-1$ and $t=2[ x=y ]-1$, and set $8\beta=\sum_{xy}\mathrm{tr}\,\rho_{xy}(sA+tB)$. Cauchy–Schwarz and nonnegative variance give

$$
64\beta^2\le4\sum_{xy}\mathrm{tr}\,\rho_{xy}(sA+tB)^2
=4\sum_{xy}\mathrm{tr}\,\rho_{xy}(A^2+B^2)\le32.
$$

The mixed term cancels because $st$ changes sign with $x$ alone. Under that extra equality even the best mean success for uniform Y/E questions and inputs is at most $(1+1/\sqrt2)/2$. The table gives 100%. **J directly refutes the extra equality** on the enlarged menu. The result diagnoses lost information. It supplies neither a Born sampler nor a two-state phase measurement.

## How to repeat it

Use the [two-exchange laboratory](../README.md) with twenty working stations, retaining every internal edge of this placement. Outside doors lead to collectors. P and H have $F=32$ or $1,024$ extra units each, both heads have two each, and each L and R has one. Everyone keeps one resident. The [opening](acquire.py) fixes the first doors. H is 33 or 3 respectively.

| Side and level | Head | T | S | L | R | U | V |
|---|---:|---:|---:|---:|---:|---:|---:|
| C · 2 | 96 | 103 | 129 | 64 | 134 | 71 | 133 |
| D · 2 | 38 | 37 | 35 | 100 | 56 | 125 | 63 |
| C · 202 | 8 | 21 | 19 | 6 | 34 | 17 | 57 |
| D · 202 | 10 | 25 | 23 | 38 | 40 | 61 | 65 |

Make L → U → L on side $x$ and R → V → R on side $y$. Both exchanges restore both balances. For each setting below make the first three payments head → T → head → H on the starting side. Then make the listed two payments on the indicated sides.

| Setting | Start | Fourth | Fifth |
|---|---|---|---|
| Y | C | C → its S | C’s S → its L |
| E | C | D → its T | D’s T → D |
| N | D | D → its S | D’s S → its L |
| J | C | C → its S | D → its T |
| K | D | D → its S | C → its T |

The laboratory holds other payers during these nine funded payments. Release to ordinary service with no further instructions or grants. No worker’s ordered list of payments changes between settings or controls, including the preparation. The totals are 516 or 14,393 payments. The order of receipts relative to payments can change.

**Why it works.** The heads start with T, H, S. An advanced arm pays S at its first service. An untouched arm pays its tip first. For E each head pays S before S serves, and S pays L, R, head in that order. Only two advances on its side buy the third payment. The head can then pay T and H with the ordinary payment from H and the extra return. J allows that early reply on C alone. D has already paid T but has yet to receive the return, so it pays H and later S and T. K interchanges the roles. For Y the C junction has already paid L. L now pays S exactly once either way. R pays S precisely if $y=1$. S’s next doors are R and head, so only the second exchange matters. N reverses the selected side. The retained contact between C’s T and D’s L does not alter this count. The ordinary three initial receipts at H and the next payment from P give 4 before any extra early reply.

**Controls.** After the source, independently enable just head → T → head on each side with flags $c,d$. The excess date is $cxy+d(1-x)(1-y)$. With neither enabled all of P’s incoming reports agree across sources, even on separate releases with each of eleven possible opposite partners. With neither control, each junction distinguishes all four preparations from its first three ordinary entries. Under Y only D’s junction distinguishes all four. Under N only C’s does. Letting each arm pay alone to refusal exposes its next payee. Even with Y fixed, registering P with C’s U instead of H reveals $x$ at receipt five. No privacy of the pooled books is assumed.

Run `python3 -IBS check.py` here for a separate reconstruction from local payments, receipts and propagated dates. Run `python3 -IB acquire.py`, `python3 -IB probes.py` and `python3 -IB separate.py` with NumPy and a C compiler to repeat the native controls and settings. Each checks its archive, both intake priorities and both allowances at both placements. Each repeats with reversed worker traversal and reversed order of the disjoint source pairs. The scores concern these finite preparations. The laboratory chooses the instructions. No autonomous frequency follows.
