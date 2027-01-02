# Does receiving a payment measure a source?

**2a and 2b · OW-26 and OW-27 · bounded opening 1486.** A difference of two entropy readings tracks changes in the proposed net source on the original funding line. Its sign depends on which opportunities the detector counts. Changing the funding can change both readings at fixed net source.

[Prediction](MODULAR_PLAN.md) · [Signed records](modular_source.json.gz) · [Exact signs](modular_source.py) · [Independent local door test](DOOR_ENTROPY.md)

## Two questions about incoming payments

Use [104 complete purchases](CYCLES.md), X at 3 and the rest of 1040 at 10. At each of 8 and 10 count L payments from 3 and B from everyone else. The two L values agree. Ask whether the j-th other receipt exists, with j uniformly chosen from 1 through kL. Keep only the binary answer. The query, equal weights and discarded information are supplied. At k = 2 count the two working doors of 3. At k = 3 include its collector door. One door alone misses receipts at 10 on the lowest settings.

Write $p_i=B_i/(kL)$ and $r_i=kp_i$. Over the whole block $3L=60216+87X$, $3B_8=29640+21X$, $3B_{10}=67392-36X$. Thus, for the measured spending fraction $f=104X/(3L)$,

$$
 r_8=95/193-(81/386)f,\qquad r_{10}=216/193-(495/386)f.
$$

For a mixture of blocks choose the block first, then the query. Hide the block label. The probabilities obey these equations with f replaced by the mean fraction. Differentiating the contrast of binary entropies in nats, $S=H(p_8)-H(p_{10})$, gives

$$
 \frac{dS}{d\langle f\rangle}
 =\frac{495\log((k-r_{10})/r_{10})-81\log((k-r_8)/r_8)}{386k}.
$$

At a fixed reference the modular comparison replaces H by cross entropy with that reference. It has exactly this slope even for finite changes. To recover the actual entropy change subtract the relative entropy at 8 and add the relative entropy at 10. At a pure endpoint the mixture test is one-sided.

The sign is decided with integers by comparing the odds at 10 to power 55 against those at 8 to power 9. Checking all 1,041 pure preparations gives

* With two doors the derivative is negative through X = 115 and positive from 116.
* With three doors the derivative is positive throughout. The **value** of S crosses zero between 662 and 663 because both probabilities are below one half and $3(B_8-B_{10})=57X-37752$.

Both priorities and all nine native blocks on the original line reproduce the predicted counts, including the four boundary cases above. The first five laps agree with [the earlier captures](TWO_CUTS.md). The signs at the other settings follow from turn balance.

## Same spending, different answers

In [balance, A and B](PAID_REPORT.md), 3 spends a net 520 of 1014 issues per purchase. At k = 3 the two probabilities change from $(130,156)/1014$ to $(145,150)/1014$ in both A and B. Thus S increases at fixed f. A and B even share the two probabilities while 19's count changes. A new funding location might carry stress in its own right. The report alone cannot identify which quantity gravitates. Neither of these entropies has been shown to satisfy the [corrected entropy balance at fixed volume](DUAL_VOLUME.md).
