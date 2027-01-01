# How late can a correction arrive?

**2a and 2b · [The four-branch experiment](README.md).** P and H can decide at partner contact **85**. Each unit of the correction can arrive separately, anywhere from contact **85 through 108** inclusive. All 45 replies on each branch in groups 16–60 of the next block match the nominal turn. At contact **109** one allowed preparation already gives P a different sign.

This removes a need for simultaneous corrections in the specified apparatus. The diagnostic pulse still arrives at 64. The experiment supplies the funding and access to the stations. The bound is in matched contacts, with no conversion to elapsed time.

## Which measurements survive?

Use the same ten working registers on Level 2 and bounded Level 202, both orientations and the default receiving priority. Count from the beginning of the current 96-exchange block, even for deliveries beyond 96. A cut follows H's triple and P's receipt of H's payment. H has already received the matching payment from P. The next scoring block keeps its original start at 96.

* P and H retain the [individual four-sign turns](README.md), the sums needed for later decisions and two more returns per branch beyond the earlier 43.
* On X+ after the first turn, H can count D at one of the eight sampled starts and C **six exchanges later**. Both signs read one four times and they agree eight times. The last comparison ends at group 60. This checks the later comparison proposed by the OpenRSI team on the two-controller operation.
* Different deliveries may leave distinguishable intermediate records, including carried credit totals. The equivalence holds for the specified readings. It makes no claim about every comparison an observer could request.

## What each buyer knows by 85

Read both local branches in groups 16–23. On the buyer's own direct receipts let $r_j$ be the partner's delivered credit. Take $r_{j+1}-r_j-1$ for $j=16$ through 22. These [seven sums](COUNTS.md#one-new-sum) leave at most two orders. After the fixed pulse, choose one sum with $80\le j\le84$ that distinguishes them if necessary. The last possible input is therefore receipt 85. Use the calibrated two-place advance of the first local branch and zero advance of the second. This replaces waiting to remeasure the full shifted words. The truncated records recover **256 of 256** individual decisions across two buyers, four turns, eight openings, two orientations and two placements.

The buyers have different information. On the [balanced holds](poles.json.gz), comparing each buyer's entire word and delivered credits at cut 64 gives H eight distinct records. P sees only five classes, **{X+, Y−}, {X−, Y+}, {Z++}, {Z+−}, {Z−+, Z−−}**. These classes persist through settlement. A controller that knows the opening from H's records cannot silently grant P the same knowledge.

## Finite delivery bound

Each buyer starts with 1,024 extra units and receives at least one unit from the other per exchange. Each can sustain all three issues for the 448 exchanges used here, even without branch returns. Thus the four branches receive fixed purchases while a correction travels. The absorbing exits do not pay back.

[The enumeration](delivery.py) follows one branch at a time. It keeps the next door and excess at each of the two stations, plus both undelivered amounts. In the buyer's lane the buyer pays one to the near station and the outer station can issue up to three. In the other lane the near station can issue up to three, including a possible return to the buyer. At each boundary before a lane acts, allow **every subset** of the remaining units to arrive. Identical tuples at the same boundary have identical possible continuations.

The enumeration checks both buyer lanes, both orientations, eight starting rotations and four splits of four units, **128 cases**. It checks the projection against the archived replies before and after the pulse. At each candidate deadline it delivers any remainder and compares with the on-time turn. If the two configurations differ at the first scored return, it checks all 45 returns and convergence by the next probe. The later decisions depend only on these returns and credit differences. Hence the argument repeats for the next turn.

Number lane boundaries from the nominal delivery at 96. Start at −22, eleven exchanges early. The first possible failures occur at boundaries +26 on P's branches and +27 on H's. Two lane visits make one exchange here, so **108 is the last safe common whole exchange**. The lane count indexes possible interventions in the replay. Each controller reads only its own records.

## Native controls

[Replay the law](delayed.py) with the same decision and spending. Hold later orders fixed. These controls use the first orientation, both placements and both service traversals. The entries are individual return bits on A, before taking a four-exchange count.

| Opening and delayed payment | Earlier delivery | One exchange later |
|---|---|---|
| Z−−, second turn, all four near units on A | 108 gives 00100101 | 109 gives 10100101 |
| X−, first turn, one outer unit on A | 110 gives 00100101 | 111 gives 10100101 |

In each comparison just the first of 45 replies changes. P counts two returns in the first four groups instead of one. The sign flips. The second example shows why a particular split can allow longer delivery than the common guarantee.

Run from this directory with assertions enabled. The first two checks use only Python. The last uses the native engine with NumPy and a C compiler.

```sh
python3 -IBS check_local.py
python3 -IBS delivery.py
python3 -IBu delayed.py
```
