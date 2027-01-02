# A second score lowers the three-copy threshold

**2a · [Same experiment and six Alice settings](THREE_TEST.md) · [Exact count](second_test.py)**

A longer Bob menu lowers the upper bound on the critical three-copy success probability for the two-index perfect word to $p^\dagger$, where

$$
 3p^\dagger-2(p^\dagger)^2+2(p^\dagger)^3+
 \frac{101}{512}(2p^\dagger-1)=\frac{79}{64},
 \qquad 0.4945918941 < p^\dagger < 0.4945918942.
$$

Thus three copies suffice for a Bell violation, and by the [two-copy lower bound](THREE_TEST.md) are necessary, whenever $p^\dagger<p\le1/2$. The exact critical probability and [PC-004369](https://openrsi.foundation/openrsi-physics/commons/p/PC-004369/) remain open.

## The modified test

Use the same six Alice settings with $J=(1,0,0)$, all 4096 Bob settings $g$, and two calibration settings described below. Keep the same rule for submitting words, collecting all flags, decoding Bob's successful signs $(a,b,c)$, scoring Alice's corrected signs $(x,y,w)$, and penalizing a forbidden reply. Replace the queries and awards by this table. Write
$$
 S=1-w+y+3yw+x-xw+xy,\qquad D=2+2w+2x-xw .
$$

| Successes | Queries in order | Award |
|---|---|---|
| None | None | $0$ |
| One | $A:0$, $B:1$ or $C:1$ respectively | $S$ |
| $A,B$ | $A:0$, then $B:[a<0]$ | $S$ if $a<0$, otherwise $D[b>0]$ |
| $A,C$ | $A:1$, then $C:1$ | $(2-2w+2y+3yw)[a>0]$ |
| $B,C$ | $B:0$, then $C:[b>0]$ | $D$ if $b>0$, otherwise $4(1-x)[c<0]$ |
| All | $C:0$, then $A:[c<0]$, then $B:[c<0\text{ and }a>0]$ | $(4+x)[b>0]$ if $c>0$, otherwise $4-y$ if $a>0$, otherwise $8[b<0]$ |

As before, average this part over $g$. For each calibration setting $\xi=\pm1$ Bob instead enters a word with entry $\xi$ at $J_h$ on every copy $h$, other entry positive. He asks index $J_h$ and returns the flag and physical sign on each success. Use no flips on the calibration settings.

For copy $h$ let $D_h$ be the sum over the two calibrations of the probability of success there, minus the sum over the two calibrations and first four Alice settings of the probability of a success there with Alice answer different from Bob's physical reply times $\xi^{d_h}$ at bit $d_h$. Use any one Alice setting in each flag-only term. Add to the main score

$$
 (35(D_A-1)+33(D_B-1)+33(D_C-1))/512 .
$$

These are linear probability comparisons with a constant shift. No trial is discarded.

## Why it works

On a deterministic local strategy $D_h\le1$. Indeed at most one of the two opposite demands can have a successful sign satisfying all four Alice checks. If an answer differs between two occurrences of the same bit at $J_h$, neither demand can have such a success, giving $D_h\le0$. Both upper bounds can be attained simultaneously at their respective copies, since Bob may always report a failure on the other demands.

For the main score, use the [same 64 representatives](THREE_TEST.md) for the six Alice rows. There is no need to split the 4096 flips into cosets here. The award is at most eight, so a single mismatch again leaves at most zero and one may maximize over consistent records. The exact maxima of the main part, in units of $1/512$, are

| Unequal copies | None | $A$ | $B$ | $C$ | $A,B$ | $A,C$ | $B,C$ | All |
|---|---|---|---|---|---|---|---|---|
| Maximum | 632 | 667 | 665 | 665 | 651 | 651 | 637 | 609 |

Subtracting the indicated calibration losses leaves at most $632/512=79/64$. The all-equal class attains this. The conditional awards for zero through three successes sum by group to $0,6,16,24$. Therefore the input product experiment gives $3p-2p^2+2p^3$ on the main part. Each $D_h=2p$. The resulting total increases strictly and reaches $5/4$ at half success, for a gap of $1/64$. Run **python3 -IBS second_test.py** to check the exact counts and both endpoints.
