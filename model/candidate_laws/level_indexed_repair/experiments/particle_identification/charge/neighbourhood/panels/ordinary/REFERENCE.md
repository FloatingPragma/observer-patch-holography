# A reference count that two observers can read

**On the varied Level 2 sphere, observers 80 and 87 each tell how many times the laboratory funded a reference pulse, even with one extra grant anywhere.** Each counts only its own receipts. On the varied Level 1 sphere the same method at 8 and 1 fails with two extra grants. Their entire local journals can agree with the wrong answer. A different comparison at the outlets resolves the ambiguity.

Level-indexed repair v0.1. The final law remains open. This is a repeatable unit of externally funded activity. The measurement requires a [survey](README.md), a promise about the extra grants and a start and end for the reading. No spacing in time between grants is specified. The question of a physical clock rate remains open. [Plan](PLAN.md) · [Contact records](standards.json.gz) · [Reader](standard.py) · [Native replay](repeat.py)

## 1 · Least funding for one turn everywhere

At the end of the survey every working station holds one unit and has paid at least once. For every door to a collector give its **working owner** one grant. This costs six units on the complete Level 0, 1 and 2 charts and thirty on Level 3. Let ordinary service clear.

Every working station will pay once through each door. To prove this, propose three payments per station. The incoming count from working neighbours plus the grants is exactly three. The proposed last payment at each site uses the door just before its ready door. These were the last doors used in the survey. They cannot form a cycle, since each final payment to a working neighbour had to precede that neighbour's last issue. Thus the [balance and last payment test](README.md#when-do-the-clocks-add) proves the proposal.

Each station has the same stock and ready door again. Its journal has grown. To restore all doors with at least one payment at every station requires at least one complete turn everywhere. Each collecting contact must therefore take at least one unit, and the total granted must cover these losses. This proves minimal funding among such releases. We do not require the entire journals to repeat.

By iteration, $k$ copies contribute exactly $k$ payments per directed door. This remains their contribution with **any** additional fixed batch. To compute totals, first clear the copies and then clear the additional grants from the restored doors. The [count argument](../README.md#from-arbitrary-settled-readings-to-a-group) gives the same totals when all grants arrive together. It does not give the same order of entries.

## 2a · A single observer counts the copies

Use the doors recovered by either lane. For each possible single extra grant, calculate its successive payments to the collector. Keep an observer with three working neighbours if every one of these calculations gives it fewer than three extra credits. The table counts the qualifying observers per lane and names the first by address in each. The two chosen readers need no report from each other.

| Level and opening | Even choices | Odd choices | Even reader | Odd reader |
|---|---:|---:|---:|---:|
| 0 default | 16 | 16 | 0 | 1 |
| 0 varied | 14 | 14 | 0 | 3 |
| 1 default | 51 | 54 | 2 | 1 |
| 1 varied | 11 | 10 | 8 | 1 |
| 2 default | 162 | 163 | 0 | 1 |
| 2 varied | 2 | 1 | 80 | 87 |
| 3 default | 563 | 560 | 4 | 1 |
| 3 varied | 513 | 518 | 40 | 41 |

From this particular surveyed clearance, with zero or one extra grant at an undisclosed address, such a reader receives $3k$, $3k+1$ or $3k+2$ credits. Dividing by three and discarding the remainder gives the count exactly. This is a finite calculation over all 6,768 candidate source placements across the eight preparations. A new survey can select different readers. The extra grant can change the doors, so continued use after such a change needs a fresh calibration.

## 2b · What two agreeing clocks miss

The laboratory funded zero, one or three copies together in each challenge. It admitted the extra grant, if any, in the same batch. All trials start from separate continuations of the surveyed bank. The lab used no extra grant or one at each possible address on Level 0 and at nine specified addresses on each larger opening. **Both readers were correct on all 414 comparisons.** This includes the blanks. The calibration preceded those native challenges. It used the same deterministic rule as the experiment.

On both Level 1 preparations, give two extra grants to 0 with zero or one copy. Both selected readers overcount by one in all four challenges. In particular, compare one reference alone with the two extra grants alone. Both give each reader three credits. On the default opening, the order distinguishes the alternatives. On the varied opening even the two ordered lists below coincide. A plus marks receipt from that neighbour and a minus marks payment to it.

| Observer | Contacts in order in either exposure |
|---|---|
| 8 | +25, −15, +15, −1, +1, −25 |
| 1 | +8, −6, +16, −16, +6, −8 |

After seeing this tie we compared the complete `journal` output of both observers on native replay, including the opening and earlier history. Each observer's book agrees between the alternatives. No rule on just these two books can recover the copy count on this larger domain.

**An independent comparison.** In each lane take the smallest payment count through a collecting door, using the working issuers' records. Each such door takes at least $k$. The additional grants produce exactly as many additional losses as grants, since every working station keeps one resident. If there are fewer additional grants than collecting doors in that lane, at least one door still reads $k$. Each lane has three such doors on Levels 0–2 and fifteen on Level 3. Each lane therefore recovers the answer on all **418** comparisons, including the four failed controls. The reported counts refer to the same trials on both traversal orders.

Run `python3 -IBS standard.py` for the archived contacts. It checks every directed count and every working receipt, covering 974,933 receipts. The compact records encode payments as 0–2 and receipts as 3–5 in local door order. Run `python3 -IB repeat.py` with NumPy and a C compiler to repeat the native comparisons, including the full journal test.
