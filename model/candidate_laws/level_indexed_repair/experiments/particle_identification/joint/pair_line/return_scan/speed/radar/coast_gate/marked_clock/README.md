# The optical detection is one of W's clock receipts

**On a single fixed detector, W's 13th receipt from S carries the source mark. W’s own records put the remote launch between its eighth and ninth receipts from that same S.** Direct release and release after reflection at the optically weighed X give these same dates. A command one tick later gives the held prediction of tick 14. The ratio of the two registered transit times is at most $5/4$ on a common uniform W clock. No part of this comparison changes inlet priority. [Original nine-contact coast](../README.md) · [Plan](PLAN.md) · [Signed books](books.json.gz)

### Which ticket saw the return from X?

After the actual optical flight from 1940 settles, put one native source bit at J and a different bit at X. Fifteen independently prepaid turns of S (32670721), the last science relay, each deliver one clock ticket to W (32670726). Another funded neighbour H also pays W. At every exposure W reads the inlets in the order V, H, S. The experiment retires each motor deposit before it can finance traffic.

W issues its command to V after S tick 8. V receives it, issues the held science down the original nine-contact path, and pays a prompt acknowledgement back to W before S tick 9. W dates detection by the first ticket **from S** carrying the J bit. An earlier acknowledgement from V can already carry that bit. W reads the sender and source bits on each individual receipt.

| Preparation | First marked S→W tick | Source bits delivered there | Extra S→W payment after the 15 prepaid turns |
| --- | ---: | --- | --- |
| J launches directly | 13 | J | Yes |
| J pays X and receives its return before launch | 13 | J and X | Yes |
| Detour upstream of J | 13 | J | Yes |
| X return, command delayed one W tick | 14 | J and X | Yes |
| Real X return, command withheld | — | — | No |
| Optical diversion, same command forced | — | — | Yes, unmarked |

The 15 clock tickets arrive even with the science withheld. On the reflected shot J issues with its own bit and receives both bits from X. S receives them from the preceding science relay. S’s first marked payment to W is an actual clock graduation. The marker remains on later ticks. On the unpowered S controls, the single ordinary S→W payment carries the same respective bits and W receives it after H tick 13. Putting both bits at J on a direct shot reproduces W’s **entire** reflected book. J’s and X’s own signed books distinguish those two preparations. Both original circulation senses and both Level 202 collars reproduce all rows. [Native acquisition](acquire.py) · [Independent reader](read.py)

### How much can the measured durations differ?

Let $S_i$ and $H_i$ be the times of W’s corresponding motor receipts in one exposure. The signed command, V issue and acknowledgement put the launch between $S_8$ and $S_9$. Detection is $S_{13}$ itself. Hence the duration is between $S_{13}-S_9$ and $S_{13}-S_8$. The $5/4$ upper bound follows on a common S period across the two shots. Weak bounds allow consecutive local events to share a physical date.

**The two S rates can also differ.** On the reflected exposure, W records $H_i<S_i<H_{i+1}$ for all 15 funded ticks; in particular $14P_{S,r}\le15P_{H,r}$ if those two clocks have constant periods on that exposure. On the direct exposure the acknowledgement precedes $H_9$ and the marked arrival follows $H_{13}$, so its duration is at least $4P_{H,d}$ if H is uniform there. The resulting ratio is at most $(75/56)(P_{H,r}/P_{H,d})$. It requires no direct S rate or shared fractional phase. Even the conditional rival $R=\sqrt{15/7}$ is outside that bound for an H period ratio below 1.0930. An independent physical comparison must set or bound any period ratio used across restored openings.

A [separately marked final payer](final_contact/README.md) puts the actual science intake at S between W ticks 12 and 13 on both coasts. Its independent mark rejects a false early answer carried by W’s own question. The active S can pay its marked 13th ticket from its clock budget. On a successful coast, the extra science work also buys the 16th payment after that budget ends. The experiment thus times a source-sensitive registration; it does not establish that the marked clock ticket carries the incident projectile’s energy. Transferring this bound to free motion requires independently bounded guide and detector delays, identification of the incident and returned carrier, and a free recoiling target. The $E/4$ rival also assumes a separately measured returned energy fraction of $1/3$. [Mass-shell implication](../../../README.md#infer-two-masses-from-one-kind-of-scattering)

Run `python3 -IBS read.py` to check the records and bounds. Reacquire all 20 preparations on each collar with `python3 -IB acquire.py` in the law’s native environment.
