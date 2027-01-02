# How far back must P and U read to set their clocks?

**2a and 2b · OW-03, OW-26 and OW-30 calibration.** Apply one duration rule to the local payment books on the [26 working blanks](ECHO.md). With the low-energy hypothesis below and a constant rate comparison, a clock using only the most recent contacts needs **42 entries** for the three echoes ending at P8. Extending the same question through P14 raises that cost to **78**. Yet keeping **one bit** from the beginning instead suffices for every window. A failure of short memory here has a measurable consequence. It puts a reply at P too early for U to have sent it.

## What information reaches the clock

A digit is a numbered local contact, 0 through 2 for issues and 3 through 5 for receipts in priority order. A group is a maximal uninterrupted sequence of issues or of receipts. Keep its entire ordered list. On the ordinary priority releases, the [reader](history.py) obtains

| Book | Beginning | Remainder |
|---|---|---|
| P on all 26 | `35 12 4 0` | Repeat this block for 14 blocks in total |
| U on 22 | `0` | P's first 83 entries |
| U on four | `01 5 2 4 0` | The same periodic groups from `35` through the retained cuts |

Compare two classes of clocks. At each entry add a positive duration determined by the last k digits including that entry. Alternatively, at each completed group add a positive duration determined by the last k groups including that group. With fewer than k, use the whole available prefix. At length k there is no extra flag indicating whether older information exists. The function must be common to P and U on all arms. Origins and constant unit conversions can differ. The group clock can place entries strictly in order inside the interval ending with the group. The prices are tested from P5 through the stated cuts, with the earlier history available to the rule.

No site identifier, absolute count, address of a neighbour, additional memory or timing signal enters these classes. These are restrictions on the proposed instruments. Observers retaining more information have other options.

## The prices on U's clock

Take $8\le n\le14$, and $m=n-5$. Keep P's issue $s_j$ through $s_n$, U's receipt $u_j$ through $u_n$, the next burst after $u_n$, and the intervening replies $v_j$ from U with their receipts $r_j$ at P. The [purchase measurement][jobs] on U gives `2010` repeated m times followed by `20`. Each blank has 16 independent purchase tickets. The n = 8 argument needs only the first 14 answers. Later cuts without tickets follow by balance on the retained books, with no further grants at U. The initial burst has fewer than three issues, so exactly one unit remains. Each of the next intakes of one or two buys that many jobs and the following burst spends them. This argument applies through the final retained burst in the test.

Require one passive autonomous description with the same fixed certain measurement on independent copies. Use U's mean excitation E above ground, action unit $\alpha$ and the budget
$$
 E(u_n-u_5)/\alpha\ \le\ 3\pi m+(16-5\pi)/3.
$$
Each period costs at least $3\pi$. The [three-return proof](ECHO.md#from-twelve-changes-to-three-returns) applies to any m here. One unequal split exhausts more than the surplus. Two internally uniform periods of different lengths cost more than $64/3$ together, also too much. Thus all $4m$ successive gaps equal some L.

The last burst after $u_n$ costs **at least L** in duration. Otherwise that shorter gap H and L are distinct overlap zeros since each separates different certain answers. The [two-zero bound](QUARTERS.md#two-distinct-zeros) requires $E(H+L)/\alpha>16/3$, while $2EL/\alpha\le(3\pi m+(16-5\pi)/3)/(2m)<16/3$.

## A sharp bound for each window

| Final P | 8 | 9 | 10 | 11 | 12 | 13 | 14 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Minimum digits | 42 | 48 | 54 | 60 | 66 | 72 | 78 |
| Minimum groups | 28 | 32 | 36 | 40 | 44 | 48 | 52 |

For the lower bound take one of the 22 books. On P the groups after $s_{n-1}$ through $s_n$ are `4 0 35 12`. The same groups occur one entry and one group later in U's book. The first starts at digit $6(n-1)-1$ and group $4(n-1)-1$ of P, counting from one. At or below either of these window lengths, the suffixes at all the corresponding steps are identical. This follows from U's leading 0 followed by the same prefix.

U's `4 0 35` take three gaps L ending at $u_n$, while the final `12` takes at least L. At P the echo $r_{n-1}$ comes on the **first** digit of `35`. Even allowing it at the end of that group gives an echo fraction at most $3/4$. But U sends the reply three quarters through its own period. With positive flights under an affine clock comparison the [echo fraction](ECHO.md) at P must be strictly larger. This proves both lower bounds. The condition is within a single arm. It does not require matching durations across independent preparations.

## Attainment and the next echo

Give digits 0 through 5 the respective prices $12,6,6,11,12,1$. Add 12 on a 4 if the history has fewer than $6(n-1)$ digits and starts with 3. On these books only P earns that increase. Equivalently each group costs 12 with a further 12 on `4` if fewer than $4(n-1)$ groups have been seen and the history starts with `35`. Use the digit split inside groups. Each version uses only its stated window.

Take U's prices as units and convert P's by the factor $4/5$. At $u_5=0$ place $s_5=-4/5$ in this comparison. Both periods take 48 units. At P the echo takes $47\cdot4/5$, at U the response takes 36, leaving $4/5$ in each direction. The four-phase detector advances every 12 units at U. The replay verifies each window on every arm, extending these dates to strict local order and all retained transfer edges across 57,522 entries. Other stations are free to choose dates. No additional exterior passage prices are imposed.

**A continuation that can fail.** Before checking the next echo in the existing archive, we predicted failure of the n = 8 assignment if the next three entries at P were `403` and the last one registered U's reply. Both conditions hold on all 26 arms. P has forgotten the initial marker. Its next echo takes only $(12+12+11)\cdot4/5=28$ in the comparison. U needs 36 to send the reply. This fails even though the four previously timed sends matched.

**Instead retain whether the first entry was a receipt.** Apply the increase on 4 whenever that bit is set. The same assignment now works for all tested windows, including the later echo, without a cutoff. This is one bit of additional persistent information beside the current digit. It does not imply that the first contact actually governs elapsed time. A clock using partner identity could also distinguish the two records. The bound leaves the energy ceiling, proper clock comparison and physical choice of clock open.

Run **python3 -IBS history.py**. The longer windows use the derived purchase answers with the explicit budget for each window. The short budget alone gives no upper bound on the later durations.

[jobs]: ../../experiments/collective_current/phase_transport/half_rate/independent_time/BETWEEN_JOBS.md
