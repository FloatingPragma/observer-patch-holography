# Two echoes on 33’s clock predict a change at 7

**2a and 2b · Bounded Level 202 · seed 1477 · pair 21.** Observer 33 sends through 52 and hears back twice on the same two doors. Both echoes take one receipt tick apiece. One follows two payments, the other 76. Their duration difference predicts the change in 7’s return under a stated timing assumption. Only the counts and contacts are measured here.

[Matched purchases](README.md) · [Original books](books.json.gz) · [Replacement launches](SUBSTITUTE.md) · [Replacement books](substitute.json.gz) · [Replay](durations.py)

## Which readings match?

On each of the three openings, after twenty pairs give one unit to 33 (A) or 52 (B). The surrounding payments identify the funded station by net outward count. Let that grant clear. Launch one unit at 7, or on a copy at 33. On every intermediate visit before absorption the incoming unit funds the next issue, with **zero further receipt ticks** at that worker. The issue can still take time.

Count the payments on the release alone, starting at zero for launch. Read each interval from the named outgoing issue through the returning receipt.

| Interval | Preparation A | Preparation B |
|---|---:|---:|
| $X$, 7’s launch to first return | 0–6 | 0–80 |
| $Y$, 33’s replacement launch to third return | 0–6 | 0–80 |
| $J$, 7’s next issue to second return | 6–82 | 80–82 |
| $K$, 9’s first issue to first return on 7’s release | 50–52 | 44–52 |

At 33 in replacement A, call the first echo $P$ and fourth $Q$. Both use local word 04, an issue to 52 and a receipt from 52. Their local credits are 82–83 and 85–86. The entire span from launch through the fourth return contains **both** echoes, plus the intervening route 33 → 16 → 33 → 54 → 33. It strictly exceeds their sum under positive flight durations and arbitrary nonnegative waits, even if the waits change from visit to visit.

## Which assumption predicts a duration?

Give each directed contact a positive duration and each turn (incoming neighbour, worker, outgoing neighbour) a nonnegative duration in comparable units. Allow every contact and turn its own value, held fixed across the four releases on one opening. Then

$$
X_B-X_A = Q-P = Y_B-Y_A.
$$

Strip 7 → 16 → 33 and 33 → 16 → 7 from both first returns. The exact ordered paths left are those of $P$ and $Q$. Even the adjoining turns at 33 agree because both echoes use 52. The two replacement launches through three receipts instead append the same four payments and adjoining turn to these paths. The replay checks the identities coefficient by coefficient. In fact only the repeated durations and the equal sums of the common parts used in the subtraction need transfer. A change of one internal wait on just one copy can break the equality. No synchronized origins enter.

## A stricter test at 18

Both $J$ intervals start at 7 on credit 141 and end at 142. Both use 7 → 18 first and 18 → 7 last. In A the intervening path includes $K_A$, the direct reversal 9 → 18 → 9. In B the whole path is 7 → 18 → 7. If just the sum of the first and last flights transfers across preparations, then

$$
J_A-J_B = w_A(9,18,9)-w_B(7,18,7)+L,
$$

where $w$ is the wait at the middle observer. $L$ includes 74 positive flights and the remaining 74 nonnegative internal waits in A. Thus equal reversal waits at 18 force **$J_A>J_B$**. Other waits can vary freely. Equal $J$ instead requires a longer wait at 18 for 7’s reversal than for 9’s by exactly $L$. Observer 11’s first issue-to-return interval surrounds $K$ with the same four payments at each end in A and B. Under the fixed price model its change must equal $K_B-K_A$.

**Control.** Give every flight and wait cost one. Then $(X_A,X_B)=(11,159)$ and $(J_A,J_B)=(151,3)$. Change only waits (33,52,33), (9,18,9) and (7,18,7) to 149, 13 and 161 respectively. Then $X$ and $Y$ each give 159 on both sides, $P=Q=151$, $J=163$ and $K=15$ on both sides. Both descriptions fit the contact orders on these isolated releases. Neither derives a physical duration from the zero intervening credits. The unresolved comparison is a duration or a bound on the two reversal waits at 18 measured independently of the returns. The net work reading alone does not identify a gravitational mass.

Run `python3 -IBS durations.py` here to check the signed paths on all three openings and both timing controls. This is a retrospective comparison on the [reference law](README.md).
