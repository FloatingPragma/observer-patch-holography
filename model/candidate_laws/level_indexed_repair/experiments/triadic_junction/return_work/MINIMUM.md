# Which purchases can leave the same next doors?

After [the six payments](../README.md#2a-and-2b--what-changes-at-the-first-receipt), every working observer holds one resident. On a separate copy one grant at any station reveals its next door in its first new issue. Compare those 38 readings after ordinary service clears. Keep every paid record, including 19's blank first receipt. The only interventions allowed here are nonnegative integer grants at working stations. All contacts and cyclic orders stay fixed.

## Why the original doors cannot be restored

On both openings, 16 last paid 19. Observer 19 has yet to issue and its first working door points to 10. In its cyclic order the door immediately before 10 points to 16. To deliver the second receipt from 16, that station issues again and 19 must also issue before clearance. Every payment to a working station with a resident requires a subsequent issue there. Returning both ready doors to their positions after the six payments would therefore require 16's last issue to precede 19's last issue **and** the reverse. This excludes even that two-door return at clearance after these purchases, at any grant budget.

## What equal future doors require

On A the next issue at 27 pays 16. On B it pays 36, one position later. Every other ready door agrees. Count all issues since the first six in the vectors $m_A,m_B$, and count all grants over the same span in $g_A,g_B$. Write $e_u$ for one unit at station $u$. Equality of the final doors forces

$$
m_A-m_B=e_{27}+3k
$$

for an integer vector $k$ of signed differences in full turns. Remove the first step of A's cyclic list at 27 algebraically. The lists then align, so the difference of incoming counts at each working station $u$ is $(e_{16})_u+\sum_{v\sim u}k_v$. This also holds for negative differences by subtracting the full turns in the other direction. Each full turn pays every door once. A collector sends nothing back. Every working station still holds one resident at clearance. Subtract the two local balances to obtain

$$
g_A-g_B=e_{27}-e_{16}+Lk,\qquad
(Lk)_u=3k_u-\sum_{v\sim u} k_v .
$$

The sum runs over working neighbours. Put value zero at a single exterior vertex joining the six collection doors. On the [surveyed graph](../../../openwave/confinement/junction/README.md), [the checker](ledger.py) verifies connectivity after every one of the 1,770 possible deletions of two edges. Thus at least three edges leave any nonempty set of working stations.

If $k$ has a positive maximum, sum $Lk$ over all stations attaining it. Internal contributions cancel and every leaving edge contributes at least one, since the values are integers. The sum is at least three. A negative minimum gives a sum at most $-3$ by the same argument. In particular **identical total grant multisets since the first six can never match all doors**. They would require $Lk=e_{16}-e_{27}$, which allows neither extremum and is nonzero.

## After the two successful purchases

Fix one grant at 16 on A and two successive grants at 16 on B, clearing after each. Observer 19 has now read the bit at credit two on both. Write $a,b$ for further grants, with $|a|+|b|\le 2$ counting both laboratories together. The balance becomes

$$
Lk=a-b-e_{27}.
$$

1. A positive maximum is impossible since $|a|\le2$.
2. A negative minimum requires $|b|+1\ge3$. Only $a=0$ and $|b|=2$ remain.
3. In that case $n=-k\ge0$ satisfies $Ln=b+e_{27}$. Any zero of $n$ forces all its working neighbours to have value zero. Working contacts alone are connected, so this would contradict the nonzero right side. Thus $n\ge1$ everywhere. Summing $Ln$ over all stations leaves only the six collection doors, each contributing at least one. The right side sums to three.

Consequently $k=0$ and $a=b+e_{27}$. The **only possible** matching purchase within this budget is one further grant at 27 on A and none on B. The [replay](README.md) tests that candidate. Any stricter comparison that fails on it while requiring the same next doors costs at least three additional grants. The argument permits arbitrary addresses and admission times before clearance.
