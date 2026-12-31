# Can 197 and 774 tell a late reply from a slow clock?

**They can recover an extra wait on the route, even when both clocks run as usual.** On the direct route a late payment makes two calls reach the same final ticket. The observers can use those coincidences to recover the times of returns by three other routes. There remains a separate question. Even with equal steps on each clock, their records allow either clock to run a little faster than the other.

These are complete Level 3 settlements of level-indexed repair v0.1. The laboratory supplies the openings, paths and reserves. The final law remains open. [Plan](PLAN.md) · [Follow-up question](PAIRS.md) · [Sharp limits on the period ratio](BOUNDS.md) · [Two walks with the same station counts](LOOPS.md) · [Can a receipt have one common duration?](WINDING.md)

A [separate preparation](OUTSIDE.md) lets 527 read nine messages without ticket numbers and predict the payments at 539. A [supply change](RESERVE.md) separates clock advance from missed inputs. The [calibration test](SCALE.md) gives an exact threshold for equal whole intervals under two phase readings.

## 2a · Two readings of the same interval

At 197 mark the first issue of each complete dispatch of three. In the gap from one such mark to the next, did 770 pay? Did 220 pay? Each answer is one bit. Observer 774 does the same with 771 and 773. Each observer uses its own book alone. The dispatches separate the gaps even when several payments arrive. The two inputs at one observer come from separate paths. They share the receiver, the dividers between gaps and the supplied environment.

Take the 110 gaps ending at dispatch 120. Find the shortest repeating word with at least two full copies for each input. Test the next 100 gaps.

| Observer | Payers | Periods in gaps | Openings with both forecasts exact | First repeat of the pair |
|---|---|---|---|---|
| 197 | 770, 220 | 8, 21 | 24 supplied and 8 with 32 short | 168 |
| 774 | 771, 773 | 3, 55 | All 36 | 165 |

Removing the reserve at 214 breaks the period test for 220 on all four such openings. The other three inputs pass. On a [separate archive](../PLAN.md), 527 finds periods 8 and 21 for 520 and 524. They predict 140 later gaps on 24 supplied openings and 24 with changed traffic. The four withdrawals at 368 break the first period test.

**What makes a step uniform?** Allow each phase of each input to give a different positive length to the following gap. Require that a phase has a repeatable length in this opening and that either input alone can measure the same gap, up to one fixed conversion of units. Absorb that conversion into one set of lengths. There is no assumption about travel between 197 and 774.

Draw a vertex for each of the \(p\) phases of the first word and \(q\) phases of the second. Join the two phases seen at each gap. Joined vertices must have equal lengths. For coprime periods, exactly \(p+q-1\) successive gaps suffice to force a single length.

* Start the phases at zero. For \(0\le i\le p-2\), gaps \(i\) and \(i+q\) have the same second phase. Thus the first phases \(i\) and \(i+q\bmod p\) are connected. Adding \(q\) cycles through all \(p\) phases. Omitting one link leaves them connected. Every second phase has a link to this set.
* With one fewer gap there are at most \(p+q-2\) edges on \(p+q\) vertices. Two components can take different positive lengths. Even indefinitely, periods with a common divisor can keep distinct lengths for distinct residues modulo that divisor.

So 28 gaps at 197 and 57 at 774 suffice once the words are known. With \(pq\) gaps every phase of one meets every phase of the other. If two proposed lengths for a matched gap differ in log by at most \(\epsilon\), any two log lengths of one input differ by at most \(2\epsilon\) through a common phase of the other. This is sharp with one side constant and the other taking both extremes. The comparison supplies no physical value of \(\epsilon\).

At each mark the last \(p\) and \(q\) bits give two rotations. Each shortest word has distinct rotations. Together they date the mark modulo \(pq\) from registration. The timed calls and returns fit within one repeat. Following the phases continuously also counts wraps. These are commensurate clocks with a finite range for a single comparison. A duration that depends on other history can evade the phase assumption.

## 1 · What crosses the route?

The direct sequence is 197, 198, 193, 32, 641, 896, 769, 774. Replace the first two contacts by four through 770, 775, 768, or the last two by four through 903, 898, 773, or both. Use each route in both directions. Each launch starts in one dispatch. Match each payment by its two homes, directed ordinal and payload. At a relay follow the earliest payment to the next neighbour after the matched receipt. Take the same route home starting in the dispatch reached at the far end. These are comparisons of ordered chains. They do not establish that a fresh message can travel on a saturated path.

The 120th dispatch at the launching end starts a direct registration. Its first arrival sets the other clock's origin. Fit the words at each end up to its own origin. To forecast each of the next 100 launches, use the [path cycles](../TERMINAL.md) and the supplied contact order. A rotation observed at the endpoint selects a position in the cycle. This gives the future exits on the path without reading the hands in the trial. A contact switches lanes. A missed exit adds a visit on the same lane. These are rules for counting opportunities between recorded marks. No duration is assigned to a service step.

## 2b · Forecasts and a separate reconstruction

| Supply at 32 | Route | Calls | Missed arrival dates | Missed return intervals | Missed returns by contact count alone |
|---|---|---:|---:|---:|---:|
| Full | Direct | 4,800 | 0 | 0 | 0 |
| Full | Detour | 14,400 | 0 | 0 | 5,812 |
| One resident | Direct | 1,600 | 72 | 140 | 140 |
| One resident | Detour | 4,800 | 196 | 356 | 2,218 |

With full supply the direct return takes seven steps. Detours take nine to fourteen. Removing 32's reserve preserves both clocks' complete 254-dispatch patterns in the matched openings. A direct return can take eight steps and a detour fifteen. The relay's actual departure lists account for every discrepancy. These are repeated calls in the same openings. Reversing priority reuses the initial hands.

**Can the comparison dispense with 32's own clock and departure lists?** After settlement, match 121 successive calls on the direct path from registration. Match a reverse train starting in the dispatch reached by registration. The reader gets one bit per adjacent pair in each direction. Are the final tickets identical? The contacts along the direct path must cooperate to identify those tickets. An endpoint alone need not know which calls reached it.

Every relay on that path except 32 pays every exit on every visit in the comparison. Two suppliers pay 32 on every visit. If it skips a particular exit, the cyclic hand pays it on the next visit. Thus the first reachable final tickets of consecutive calls coincide exactly when the first call waits there. Across the 64 registrations, 72 of the first 6,400 adjacent pairs coincide. A strictly increasing correspondence between raw launches and these arrivals would miss them.

Write \(b_k\) for the coincidence bit and \(y_k\) for the arrival date relative to registration. Then \(y_k=k+b_k-b_0\). To recover the reverse list, let \(d\) count contacts from the start to 32. The reverse train starts after seven contacts and \(b_0\) extra visits. It reaches 32 after another \(7-d\) contacts. Its first crossing is therefore \(7-d+b_0\) visits after the first forward crossing. Leave the uncovered part unknown. Each detour looks up the corresponding crossing after accounting for its own earlier waits.

These two lists and the endpoint words recover **every arrival, return and intervening wait**, including all 496 missed returns. Moving both lists one place spoils 280 direct and 688 detour return intervals. The lists include later calls and reuse direct tickets on common parts of the routes. This is a reconstruction after settlement. Only the original forecasts in the table use information through registration alone.

## Reproduce the comparisons

Use placement one, stock 10,200, seeds 54709 and 55313, both priorities and five marks. Each of the four choices has six supplied preparations, two matched withdrawals at 32 and one withdrawal at 214. [Design](design.py) · [Reserve calculation and settlement](settle.py)

From this directory run the following commands. The first uses the reference law's native dependencies. It settles both traversal orders, compares their fingerprints, checks the shortest path on the whole working graph and checks the archive. The other commands use only the Python standard library.

```sh
python -IB settle.py
python -IBS read.py
python -IBS route.py
python -IBS bounds.py
python -IBS loops.py
```

Archive SHA-256 for [the retained books](echoes.json.gz) is
`4fee0546c59deb601f99abae0a8044b88ef4fe7993f945f66b356b1d1d4006da`. Each trial includes the fingerprint of its entire settlement.
