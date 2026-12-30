# One recorded door predicts how many outside readings can occur

Observer 0 and its neighbour 7 form an interior on this four-station Level 2 apparatus. The two outside stations, 33 and 65, each have three numbered paying doors. When 0 last paid 7, the outside observers recorded **all nine possible pairs** of last doors. When 0 last paid 33, they recorded **six**. The three missing pairs would all require 33 to have last paid 0 back. The same prediction held when 33 or 65 took 7’s place in the interior. [Registered prediction](PLAN.md) · [Door surveys](books.json.gz)

For example, fix 7’s last door at 0. Read the first digit below as the numbered door at 33 and the second as the door at 65. Even two doors that empty into the same collector have distinct issue receipts at their owner.

| Last recipient paid by 0 | Outside pairs on the recurrent class | Other surveyed settings |
|---|---|---|
| 7 | 00, 01, 02, 10, 11, 12, 20, 21, 22 | None |
| 33 | 00, 01, 02, 10, 11, 12 | 20, 21, 22 |

### Which records distinguish the settings?

Each home starts with one resident grant. Four buyers on separate copies of a cleared preparation each bought one more grant. Their first paid doors give a four-number signature. After each of those purchases cleared, four buyers again measured the signature on independently restored copies. The experiment retained the whole sequence of issues, the receipts at the other working endpoints, and each book's starting credit and debit ordinals.

Of the 81 possible initial settings, **54 recur**. From each of these 54, purchases can reach every other one. Every donor permutes this class. Each of the remaining 27 settings can reach the class and cannot be reached from inside it. The survey of these 27 controls recovered precisely the missing door choices. At a transient opening the last-door *phase* denotes the predecessor of the measured next door. A fresh opening has empty books.

To recover the actual preceding issues we followed each setting through six consecutive purchases. The same six grants were admitted one at a time, twice at 7, twice at 33 and twice at 65. After this uninterrupted sequence, each of the 54 recurrent settings reappeared under the four independent next-door probes. Each station had made exactly three actual issues. Its last issue directly verified its own door in the examples above. Each of the other 27 settings finished on the recurrent class with a changed signature. Both opening seeds and both inlet priority orders gave the same routes. [Follow-up registered after the first survey](CYCLE.md) · [Uninterrupted payment books](cycles.json.gz)

### The entropy balance

Suppose buyers independently select their next address with fixed positive probabilities at the four homes. The stationary weights are exactly **1/54** on each recurrent signature. Every donor preserves that distribution because it permutes the signatures. Directed reachability makes the distribution unique. These claims concern the fresh-door readings available from each copy. Observers retain the paid history that brought them there.

Let $p$ be the probability of a crossing last issue at 0. There are two internal door pairs when 0 paid the inside leaf and six when 0 paid an outside leaf. Each internal pair has nine or six compatible outside readings respectively. The stationary counts are therefore 18 and 36, giving $p=2/3$. Vary $p$ with equal weights within each of the two groups. In nats, the interior reading entropy and the mean logarithm of the independently counted exterior capacity are

$$
H_{\rm in}(p)=-p\ln p-(1-p)\ln(1-p)+(1-p)\ln2+p\ln6,
\qquad C_{\rm out}(p)=(1-p)\ln9+p\ln6.
$$

At $p=2/3$ the slopes are **+ln(3/2)** and **−ln(3/2)**. Their sum is stationary, with second derivative $-1/[p(1-p)]$. On this equal-conditional family the outside capacity equals the conditional entropy of the outside readings given the interior pair. Turning this finite count into a physical area term requires an independent geometry and a fixed-proper-volume comparison. The experiment supplies a statistical reference, an observable carrying its boundary cost, and the funding and cut on which the cancellation holds.

Run `python3 -IBS read.py` to check the original and follow-up books against an independent single-grant solver, list which donor mixtures act transitively, and print actual six-versus-nine samples on all three cuts. In the native environment run `python -IB acquire.py` and `python -IB acquire.py --cycle` to reproduce both archives.
