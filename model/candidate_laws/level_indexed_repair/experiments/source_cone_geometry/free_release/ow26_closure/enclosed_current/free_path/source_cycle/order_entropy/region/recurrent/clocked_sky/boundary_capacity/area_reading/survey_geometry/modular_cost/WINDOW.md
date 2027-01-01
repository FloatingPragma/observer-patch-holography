# How long can 2 trust the old census?

**2a and 2b · A3, OPH-02, OPH-03, OPH-15 and OW-26 calibration.** Observer 2 marks starts using only past replies from 7. On one release this recovers all **360** six-home reports with equal frequency. The same reports predict **61 consecutive routes** on the six books and **79 consecutive signed intervals** at 2. The next interval gives a test of conditional probability. Among the 141 starts with a reply on launch 2, the old census predicts **zero** replies on launch 80. Observer 2 hears **two**.

[Signed books](window.json.gz) · [Original books](forks.json.gz) · [Exact comparison](window.py) · [Geometry test](SECTIONS.md)

## What changed

Run level-indexed repair v0.1 on the Level 2 [nested forks](FORKS.md). Keep the one plus mark and opening deposit at 12, feeding 25 then 2. Take 28,800 extra units so that all the required intervals finish. At 96, numbered door 0 now pays 129. Its other doors still pay the collector and 33. The doors at 129 pay the collector, the collector and 96. Use seeds 1477 and 2, both receipt priorities and both traversals. Every worker starts with one resident unit. The old reference pools one full cycle of each lag from the original eight banks with 10,800 extra units. More fuel at 12 affects neither isolated routes nor the continued [signed intervals](LATE.md#what-2-hears-on-a-continued-drive).

Use launches from 2 to 7, numbered from 1 at the marked start. Keep **all consecutive launches** after marking once. A reply is a receipt from 7 before the next launch. In a full interval 2 retains the ordered origins and numbered issues between launches. For the six-home comparison trace receipts by sender and directed ordinal, retaining the numbered issues at $(7,0,65,33,96,38)$. Treat payment through 96's door 0 as an outlet in both books. Ignore the issues at 129 in the projected route. Any further issue at 96 counts. A receiver who inspects the new payee or raw priority slots can distinguish the apparatus earlier.

An isolated trip that reaches 129 either ends there or returns to 96 and immediately takes collector door 1. It cannot continue to 33. The maximum remains eleven issues, checked for all $3^7$ choices. Thus the [same clearance proof](FORKS.md#why-the-longer-trips-still-clear) applies, and the returning lengths at 2 use the old table. Service visits only enter this proof. Neither launch counts nor issue counts give a common elapsed time.

## A selector on two independent books

On the new tree a complete cycle of 939 launches visits every legal list once by the [coprime calculation](SECTIONS.md#a-prediction-with-one-more-leaf). Read the last issue of each home before the launch, after matching the books. At 96 keep one bit. Each time a payment through door 0 has been followed by a receipt at 96, set the bit according to whether that receipt came from 129. Until the next such receipt keep this answer, even if a new query is pending.

* If 96 last used door 1 or 2, the most recent query has a recorded answer. The bit holds exactly when 129 last used door 2 to pay 96.
* If 96 last used door 0, the latest query is pending in its book. The two legal last doors at 129 are 0 and 1. Only 0 follows a return on the preceding query.

Thus exactly one extension of each old report is marked, including 120 reports of each lag. All old lists now have frequency $1/360$ and the missing entropy $\ln 3-H(w)$ vanishes. Keeping all starts would weight the 141 lists with last door 0 at 96 twice each and the other 219 three times each.

At 2 write a bit for each reply or loss. Enumerate the 939 positions cyclically. Group them by the preceding bits and check whether a group includes both values of the mark. At **124** bits every group agrees, at 123 some disagree. With 132 bits each group is a singleton, with 131 some coincide. Thus 2 can select before launching or even reconstruct the entire list, without a new message from 96. These widths concern consecutive reply bits alone.

## When the first prediction fails

For each start compare both books with the original continuation from the six earlier issues. Of the 360 comparisons, four routes first change on launch 62. The six digits in order are $12i20j$ with $i=1,2$ and $j=0,1$. Two intervals at 2 first change on launch 80, precisely the cases $j=1$. The replay exhausts the remaining comparisons too. Every marked block has a distinct first 41 bits under the [old reading](LATE.md#a-single-bit-that-keeps-all-the-distinguishing-power).

Here is a ceiling for **any** addition of a cleared branch on this outlet, keeping the six initial reports. Require a single reciprocal link at 96, one door of the new root leading back, three cyclic doors per worker, no other funding, no retained excess and isolated terminating trips. Start at 121201. The last payment of 96 went to the root. On a legal cut that root cannot have last paid 96. It must return on one of the next two calls at the latest, even if it also spends on receipts from its own children.

* The old trips through this outlet occur on launches 24 and 62. Until the first return, the six routes agree. A return forces 96 to issue once more, through door 1 to collection. This breaks the route on that launch.
* The next visit to 96 comes 18 launches later in either case. It now pays 33 through door 2 where the old trip would end through door 1. The ensuing payments go to 38, 33, 0, 7 and 2. Observer 2 therefore hears a changed reply on launch 42 or 80.

The marked 129 experiment attains both ceilings. A different attachment or a root with no return door lies outside this argument.

## One comparison excludes every old mixture

Write $R_j$ for a reply on launch $j$. Count the following events at 2. The denominator is 360 in both rows.

| Starts | $R_2$ | $R_{80}$ | $R_2$ and $R_{80}$ |
|---|---:|---:|---:|
| One copy of every original list | 141 | 141 | 0 |
| Marked by the previous replies | 141 | 143 | 2 |

Consequently $P(R_{80}\mid R_2)$ changes from 0 to $2/141$. Every possible old start forbids the pair. Even arbitrary positive reweighting of old starts must miss at least $1/180$ in total variation on 80 intervals. The uniform comparison attains this minimum because only two paired words differ. The same distance holds for reply bits alone. On the whole 939-cycle, with the mark omitted, two replies **37** launches apart already occur three times and are impossible on the old tree. This is the shortest such positive separation, by enumeration.

### What if only the words at 2 have to match?

Drop even the match of the six initial reports. A different choice of starts can hide the effect longer. For each width count each old word with multiplicity. To take a subset of 360 positions from the 939, every old multiplicity must be available. For arbitrary nonnegative weights it suffices that every old word occurs. These conditions suffice because groups with distinct words are disjoint. The 132 earlier bits let 2 implement any fixed subset without reading the future.

| Consecutive readings | Best subset | Best reweighting |
|---|---:|---:|
| Full intervals at 2 | 92 | 92 |
| One bit distinguishing a reply with just one receipt before spending through X | 94 | 94 |
| Reply alone | 101 | 106 |

The reader tests both conditions at each boundary and one beyond. Agreement at greater width implies agreement on every prefix. These bounds refer only to the 129 apparatus.

## Which conclusion transfers?

On all four banks take starts 321 through 1259 of the 1,612 launches. [All seven contact counts](SECTIONS.md#a-prediction-with-one-more-leaf) agree with the prediction at each centre, for the whole cycle and for the selected census separately. At the selected starts the six earlier reports have maximum entropy. After any of the first 61 trips the same statement holds because the old continuation permutes the 360 lists. On the full seven-home cycle the work ruler is different. Selection retains the new apparatus. Erasing its reports and physically omitting it answer different questions.

This establishes exact frequencies and passive conditioning on the named books. The starts overlap. They represent a finite census with no independence assumption. The preparation, selection and identification of numbered outlets are specified. The result supplies neither a noncommuting measurement rule nor a conversion from work area to proper area and acceleration.

Run `python3 -IBS window.py` beside `forks.py`, `late.py` and `sections.py`. Add `--acquire` in the reference environment to repeat the four enlarged banks. Use `python3 -IB forks.py --acquire` for the old ones.
