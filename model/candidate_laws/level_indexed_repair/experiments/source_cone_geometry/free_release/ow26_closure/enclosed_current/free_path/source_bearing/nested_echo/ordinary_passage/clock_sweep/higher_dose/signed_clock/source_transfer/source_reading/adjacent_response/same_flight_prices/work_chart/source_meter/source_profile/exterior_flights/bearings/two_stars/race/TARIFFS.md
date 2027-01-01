# A port price that passes the receipt test

**2a and 2b · Bounded Level 202, seed 1477.** The [five payments](THIRD.md) rule out fixed increments for all receipts and all issues at each observer. If the increment can also depend on the **local gateway**, a single positive price table fits all twelve runs. Three early inequalities determine an exact range of two parameters. Every choice in that range gets the later receipt order right.

[Checker](tariffs.py) · [Twenty pairs](../repeated/README.md) · [Ordinary journals](books.json.gz) · [Two follow-ups](third.json.gz)

[Dating each issue too](GATEWAYS.md) fails for every such table with a common translation. [Continuing the two emitters](TRANSFER_CLOCK.md) instead of adding the special preparations tests even the receipt-only fit.

**One omitted comparison matters.** [A relay in the earlier source experiment](FULL_CLOCK.md) excludes this whole family on the extended domain. Two other tables pass even with those earlier paths included.

## When the clock is read

Use the same three openings. After twenty pairs, prepare at 33 (A) or 52 (B), release at 7 and buy twice at 7 or twice at 33. At each receipt, count **every** signed entry through that receipt, starting from version one of that observer's book. Sum the following prices. The columns are the gateway numbers in the signed records. At 7 they face 0, 16, 18. At 18 they face 7, 35, 9.

| Reader | Entry | Gateway 0 | Gateway 1 | Gateway 7 |
|---|---|---:|---:|---:|
| 7 | Receipt | 1 | 1 | $m$ |
| 7 | Issue | 1 | 7 | 25 |
| 18 | Receipt | 22 | 1 | 14 |
| 18 | Issue | $m$ | 1 | 1 |

Write $X_i$ for the sum at 7's receipt $i$ and $Y_j$ for the sum at 18's receipt $j$ **plus** a fixed offset $h$. Take $m>0$. The prices of intervening issues enter the next receipt reading. They prescribe no issue dates. The comparison can use these affine dates directly. Applying the same increasing logistic $t\mapsto(1+e^{-t})^{-1}$ gives the same ordering on a bounded interval with derivative $u(1-u)$ in the respective accumulated indices.

## Which comparisons pass?

Require both of the following.

* For each of the 91 direct payments between 7 and 18 in a run, the sender's last receipt before issue must precede the ticket's receipt. This includes the history before the twenty pairs.
* For the 40 purchases in those pairs and the four subsequent purchases, keep **all** receipts at the two readers in the order along the serial payment paths. Start after both readers' last receipts at the preceding cut. Order between separate purchases is part of the supplied preparation.

For this table these requirements hold in every run precisely when
$$
 231<h<233,\qquad h<m+2.
$$
Indeed three comparisons before the intervention have gaps
$$
 X_6-Y_2=m+2-h,\qquad X_{109}-Y_{69}=233-h,\qquad
 Y_{71}-X_{112}=h-231.
$$
The first uses the first ticket from 18 to 7. The others use the earlier serial paths. To check sufficiency write $Y_j-X_i=h+km+b$ with $k$ the count of 18's issues to 7 minus 7's receipts from 18 in the specified prefixes. For a serial credit compare it just to the other reader's latest credit, since each reader's own dates increase. Taking minima in the required direction over the signed comparisons gives the following exhaustive table.

| Required order | $k$ | Smallest gap, direct | Smallest gap, serial |
|---|---:|---:|---:|
| $Y_j<X_i$ | $-1$ | $m+2-h$ | $m+217-h$ |
| $Y_j<X_i$ | 0 | — | $233-h$ |
| $X_i<Y_j$ | 0 | $h-231$ in A, $h-227$ in B | $h-231$ |

For **$m=231,h=232$** the smallest gap is one. For each individual run the two observers can interpolate all other events on the 44 serial paths in strict order between the assigned receipt dates, with positive deliveries and waits. For the preceding history the test uses the 91-ticket list and the two readers' local order only. Other paths before the train could impose further conditions.

## The change at 141

On both follow-up choices and all three openings,
$$
 Y_{104}-X_{141}=
 \begin{cases}
 h-231 & \text{after preparation at 33},\\
 h-239 & \text{after preparation at 52}.
 \end{cases}
$$
Hence the earlier bounds force the order to reverse. At the displayed example $X_{141}=9948$ and $Y_{104}=9949$ or $9941$. This is a check of fitted prices. The fixed entries of the table were found using all twelve runs, so the later comparison was visible during the fit.

**A stricter reading fails.** In A, ticket 54 to 18 leaves 7 immediately after receipt 141. If one dated that issue by its cumulative price too, it would be at $X_{141}+25$. Its receipt at $Y_{104}$ is less than two units after $X_{141}$. This excludes that extension of this table. The receipt fit neither calibrates physical time nor assigns a flight duration or a mass.

Run `python3 -IBS tariffs.py` here. It runs the THIRD checks, matches the 44 paths to both signed journals, confirms the gateways and ticket ordinals and compares the constant and variable terms in each gap. No new purchase is used.
