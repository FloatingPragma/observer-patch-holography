# Can the readers check the three extra orders?

**2a · Yes, under an independence assumption.** Keep the [old preparation frequencies](../device.py). Let the new order bits $r,p,q$ have an unknown joint distribution common to all preparations and independent of each old ticket. They may be correlated with one another. In this model seven observed contrasts suffice to check the equal weighting used in the [proof](PROOF.md).

Disclose group A's writer books. At each writer the first two entries tell which came first, the issue or the receipt. Read +1 for issue first and −1 otherwise. Let $a$ be the product of the U and V order signs, and $b$ the product of the U and V′ order signs. Let $d,e$ be the two alternative first outlet signs of D, U or straight V respectively, measured on separate copies.

Compare balanced Z to balanced M. Subtract the mean of the second pool from the first. Write $P=(-1)^p$, $Q=(-1)^q$, $S=(-1)^r$. Average the second column over the unknown distribution.

| Reading | Difference |
|---|---:|
| $a$ | $-P/4$ |
| $b$ | $-Q/2$ |
| $ab$ | $PQ/4$ |
| $ad$ | $-SP/4$ |
| $bd$ | $-SQ/2$ |
| $abd$ | $SPQ/4$ |
| $ae$ | $-S/4$ |

For example $a=(-1)^{v_0}P$ and $e=SP$. The old means of $(-1)^{v_0}$ are −1/2 and −1/4 respectively. The [exact calculation](calibrate.py) checks every coefficient using the paid orders and local response table.

**If all seven differences vanish, every triple has weight 1/8.** These are all the nonconstant sign products on three bits, an orthogonal basis together with the constant. The probability of three zero bits is the expectation of $(1+P)(1+Q)(1+S)/8$. Changing signs extracts any other weight. With absolute errors $\epsilon_i$ on the differences and coefficients $c_i$ in the table, each inferred weight differs from 1/8 by at most $\sum_i\epsilon_i/(8|c_i|)$.

Drop each contrast in turn. Keeping the four triples with the omitted sign product positive passes the other six and breaks the omitted one. For example choosing $r=p+q$ modulo two preserves all individual and pair frequencies and breaks $abd$. The seven contrasts can be obtained from two experimental choices.

**Where the implication stops.** If the source can consult the original ticket, set $r=v_0$ and keep $p,q$ fair and independent. All seven differences vanish, yet D’s U reader sees a minus on 3/4 of balanced Z against 5/8 of balanced M. The present preparation explicitly crosses the original tickets with all eight triples. This gives a calibration test for another source. Preparation independence and the old enrollment remain supplied.

**Allowing correlations.** With [seven complete distributions](PANELS.md) the observers can check every instruction weight on each sharp preparation even if the source can consult the old ticket. The additional T preparation takes 22 settings to check all accessible predictions.
