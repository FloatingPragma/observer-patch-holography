# Two returns move one payment

**2a and 2b · H sees a delay on its own clock.** Changing how the two [return streams](../README.md) are paired moves one payment from P to H one turn later. The total number of payments from P stays fixed. The entire history of either branch separately has the same distribution in both preparations. Giving P **one more unit** removes the difference at H.

| Level 202 placement | P | H | Witness W | n | P receipts at H through settlement |
|---|---:|---:|---:|---:|---:|
| First | 662994 | 662999 | 662996 | 29 | 186 |
| Second | 1728332 | 1728345 | 1728350 | 30 | 185 |

## The measurement

H counts its own triples of issues. Ask whether P paid between H's $n$th and next triple. P numbers its incoming groups by the receipt from H in each group. Complete that group before any grant. The records match through the comparison, with no common time unit.

After P's group 22 give one unit to either F or Y on the fast branch and one to either S or X on the slow branch. After P's group $n+1$ give each unused endpoint one unit. Every endpoint gets exactly one unit per run. Use both choices in each preparation equally often.

| Preparation | First grants | P's balance after n | H receives from P in interval n | In interval n+1 |
|---|---|---:|---|---|
| Same ends | F and S | 5 | Yes | No |
| Same ends | Y and X | 3 | No | Yes |
| Opposite ends | F and X | 4 | Yes | No |
| Opposite ends | Y and S | 4 | Yes | No |

In either pool the expected balance is four. The fraction of late payments is **1/2 versus 0**. This is an exact count on the four preparations. P itself can distinguish all four cases.

## Why H gets a different answer

Start P with $n$ units, H and D with 321 each and F, Y, S and X with one each. Aim P's first door just past H so that H comes third. Start all other hands, masks and stocks at zero. The opening and schedule were chosen by exploring these two placements.

P can reconstruct its balance by counting its own issues and receipts. After group $n-1$ it has five units on every copy. It pays three and gets one back from H. F also pays exactly when F got the early grant. S does the same on its branch. That gives the four balances above. P must retain one unit, so it can pay its third door if and only if it holds at least four. The second pair of grants comes after this decision. A control gives P one extra unit just after group $n$. All four controls then give identical complete books at H.

## Which records agree?

The [replay](read.py) compares every ordinary payment through settlement. The joint books of F, Y and D depend only on the fast choice. The books of S and X depend only on the slow choice. Apart from these branches, only P and H have different ordinary books. In H's book the sole change is the location of that one P receipt.

The passive marks exchanged by H and W carry additional timing information. W's ordinary book agrees throughout, but its marks differ at three entries on the first placement and one on the second. H's marks differ at one entry on the first and none on the second. The extra unit removes these differences too. The effect follows from the ordinary reserve requirement on a payment. It gives a direct test of joint arrival timing and supplies no duration in seconds.

## Replay

Run `python3 -IBS test_threshold.py` here. The [archive](books.json.gz) contains 16 releases and 223,408 delivered payments, excluding the sink. With the [native dependencies](../../../README.md#replay), run `python3 -IBu acquire.py`. Both frontier orders must reproduce the complete records.
