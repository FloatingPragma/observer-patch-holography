# Four junction settings predict the last receipt

**2a and 2b · What reaches the last observer?** How often does the [terminal](../../README.md) receive mask 5 on its only receipt when the writers use straight order and the detector selects N (7)? Four other settings at the junction determine that frequency for **every mixture of the 64 writer choices**. No three fixed settings suffice. Even all seven other straight settings together can leave the answer open.

**Credit.** We applied Emad Mostaque’s [determination criterion and complete answer set](https://github.com/emad-ii/tfp/blob/38712be438c93e6f91ec6fb443898ebe425bacd3/proof/Edition/RelationalMethod.lean#L11-L96) from [*Intelligent Epistemology*, Results 2 and 3](https://github.com/emad-ii/tfp/blob/38712be438c93e6f91ec6fb443898ebe425bacd3/manuscript/CLAIMS.md#L7-L8). Group possible preparations by the records retained. Report the full range of answers within each group. A prediction is determined when that range collapses to one value. The four settings, identities, bounds and archive checks below are our application to OPH.

## The comparison

Use the [three pairs](../../../README.md) and [archived books](../../../books.json.gz). Identify signs $a,b,c$ by the calibrated incoming doors on the junction's first three receipts. Masks 3 and 5 give $+1$ and mask 7 gives $-1$. The return relay carries the junction's union to the terminal. On straight N the terminal sees mask 5 exactly when all three signs are positive.

| Placement | Junction | Incoming codes for $a,b,c$ | Relay | Terminal |
|---|---:|---|---:|---:|
| Complete Level 4 | 1028 | 5, 3, 4 | 1031 | 1024 |
| Both bounded Level 202 mounts | 32674306 | 4, 3, 5 | 32674311 | 32674308 |

A setting fixes both the gate order and the detector choice. Use fresh copies with the **same distribution of writer instructions** across settings. Allow the [two programmed orders](../../../device.py) and eight detector choices. Exclude direct straight N, private writer books and ticket matching across settings. Local receipt order dates each event. No travel times are inferred.

Write $E_s$ for a mean in straight order and $E'_s$ for turned order. The terminal frequency $p$ satisfies

$$
8p=1+E_3[a+b+ab]+E_5[ac]+E_6[c+bc]+E'_1[abc].
$$

On a ticket expand $(1+a)(1+b)(1+c)$ at straight N. Straight settings 3, 5 and 6 select the same branches as N for the indicated terms. For the last term write $v=(v_a,v_b,v_c)$ for the three split bits. Turning changes the first split to $v_a\oplus v_b\oplus v_c$. Turned 1 therefore gives the straight N product on every ticket. Averaging proves the result. The turn is a calibrated preparation operation.

The [replay](read.py) checks this identity on each ticket at each mount. The original T+ and T− rates are **1/64 and 15/64**. Reweighting can preserve all three-sign product means while changing the branch comparisons and terminal counts. Errors of at most $\epsilon$ in each of the seven signed means cost at most $7\epsilon/8$ in the prediction. Add the terminal's own error for a comparison. The archive uses exact census counts.

## Why three cannot suffice

Let $t$ encode which first signs are negative. For each row below, split the 64 tickets into two uniform groups by the parity of the indicated bits of $t\oplus v$. In every row the even group clicks on 8 of 32 tickets and the odd group on none. The replay compares the frequencies of **all exterior books together** at each of the 15 permitted settings.

| Bits used | Only settings that distinguish the two groups |
|---|---|
| $a,b$ | Straight 3, turned 3, turned 7 |
| $a,c$ | Straight 5 |
| $b,c$ | Straight 6 |
| $a,b,c$ | Turned 1 |

These lists are disjoint. Any three fixed settings miss at least one pair. The bound concerns separate distributions on fresh copies under the stated menu.

## How much remains unknown at the original T readings?

**Five allowed splits.** Use the original T split list $1,2,5,6,7$ and retain the full straight exterior distributions at settings $0,1,2,3,4,6$ separately on each pole. Write $U_s=E_s[abc]$. On every allowed ticket the products at $0,3,4,7$ sum to zero. Hence $\tau=U_7=-U_0-U_3-U_4$ is $-7/8$ on T+ and $+7/8$ on T−. The singles and the $ab,bc$ moments vanish by settings 3 and 6. Only $x=E_5[ac]$ remains undetermined. The probability of each sign triple at N is

$$
(1+x ac+\tau abc)/8 .
$$

Nonnegativity forces $|x|\le 1/8$. The [second control](../README.md#two-controls-on-the-same-archived-trials) and the reversal of its count changes attain both ends while preserving all six distributions. Mixtures fill the interval. One extra frequency, $g=\Pr_5(a=c)$, fixes $p=(2g+\tau)/8$.

| Pole | Attainable $p$ | At $g=7/16$ | At $g=1/2$ | At $g=9/16$ |
|---|---|---:|---:|---:|
| T+ | $[0,1/32]$ | 0 | 1/64 | 1/32 |
| T− | $[7/32,1/4]$ | 7/32 | 15/64 | 1/4 |

**All eight splits.** Even retaining all seven other straight distributions of the original T preparations allows $[0,13/64]$ on T+ and $[3/64,1/4]$ on T−. The singles and pairs now all vanish at N, so $8p=1+U_7$. On each ticket the signs of the four products at 1, 2, 4, 7 multiply to one. Negating the second makes their sum $\pm2$. Thus $|U_1-U_2+U_4+U_7|\le2$. The first three terms contribute $11/8$ on T+ and $-11/8$ on T−. Intersect with $|U_7|\le1$.

For the two T+ endpoints use signed counts in split order 0 through 7,

$$
(-1,9,21,-1,1,-17,-5,9),\qquad (12,-4,8,12,-12,-4,8,-4).
$$

The sign chooses the initial product. Distribute the absolute count equally among the four orientations with that product, rounding down. In the first list each split has one extra copy. Assign its three initial minus bits as $(v_c\oplus1,v_a,v_b)$. For T− reverse the signs and use $(v_c,v_a,v_b)$ for the extra copy. The replay verifies all seven exterior distributions separately, both terminal endpoints and all balanced distributions in both gate orders. Each endpoint uses 64 copies per pole. Mixtures fill the stated intervals.

## Replay and scope

Run **python3 -IBS read.py** and **python3 -IBS test_read.py** here. The [tests](test_read.py) reuse the 3,072 existing trials. The controls change their multiplicities. All predictions are retrospective. A classical writer realizes the table. The origin of the weights and any common quantum representation remain open.
