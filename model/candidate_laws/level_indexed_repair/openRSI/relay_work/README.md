# Two purchases predict how a distant observer groups its returns

**2a and 2b · Bounded Level 202, seed 1486.** Before a worker receives five extra grants, measure how much it can pay at each of its last two intakes. Can this predict what another observer will record? **Yes on the ten selected openings.** Observer 40 or 19 records eight returns in sixteen turns. The two prices predict whether those returns arrive singly or in pairs. The prediction held in all **1,840 comparisons** with both prices measured. One price missed 320.

The [finite proof](WINDOWS.md) covers thresholds **5 through 100** with the same sponsor window. [One additional comparison](COMPARISON.md) resolves the four ambiguities left by six complete passive books and both sponsor reports when we admit all 324 openings.

[Timing and sharp limits](WINDOWS.md) · [Earlier preparations](../../experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/list/click/arms/twins/exchange/README.md) · [Earlier measurements](../../experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/list/click/arms/twins/exchange/visits/README.md) · [Source records](source.json.gz) · [Three issues](customers.json.gz) · [Nine issues](long.json.gz)

**Which timing measurements would distinguish geometries?** [Two local replies](REPLIES.md) separate handling from round-trip transfers in a stationary model. The two round trips alone admit a static line. A [six-link circuit](CYCLE.md) tests the one-dimensional interpretation when all six ranges are known.

**Do payment counts settle every clock comparison?** [One receipt gap at 40](SPANS.md) spans three at 23 and the next fits inside three. Two early payers tell when the order inside an intake changes the sharp clock bound. [Records](spans.json.gz) · [Acquire](spans.py) · [Check](span_check.py)

**Which histories agree on later payments?** [Two turn counts and four jobs](PAYMENT.md) distinguish 220 classes for the stated comparisons. Sixteen early readings predict the costs of 1,944 later purchases. [Six jobs](jobs.json.gz) · [Later prices](spend.json.gz) · [Acquire](spend.py) · [Check](payment.py)

**Can the readers dispense with the starting order?** [Eight receipts from three observers](THREE.md) suffice without it. A lookup built on one arm predicted the distant returns on both arms in 648 further releases with a later grant. [Reader](three.py) · [Acquire](mixed.py) · [Records](mixed.json.gz)

## What the observers do

The source pair is 21 and 38, or 10 and 3. Both initially face the collector. Give one unit to the first or the second of the pair. The six others start with one each. Use the [ten settings](../../experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/list/click/arms/twins/exchange/README.md#which-records-are-shared) in which the two choices previously gave the same signed entries at all six other workers and the same carried marks at both sponsors. Test each setting under both receipt priorities. Fund the first sponsor with 600, let it issue three payments, then fund the other with 600. Follow each for 160 turns.

| Initial unit goes to one of | Worker tested | Relay | Other customer of relay | Far sponsor |
|---|---:|---:|---:|---:|
| 21, 38 | 38 | 23 | 10 | 40 |
| 10, 3 | 3 | 8 | 21 | 19 |

The worker counts receipts. Stop at the end of the first intake that brings the total to at least $m$. An intake is a group of receipts between runs of issues. On a separate copy hold the others and ask the worker for three consecutive payments. If refused, give one grant and retry. Let $B$ be **three minus the number of grants bought**. Three payments restore the starting door. Both ends record each transfer between workers. Use another matched copy at the preceding distinct intake for $B_-$. A repeated threshold at the same intake gives no second measurement. [The reader](timing.py) checks the common prefix and absence of any intervening intake.

On the untouched release give five grants to the worker at the chosen intake. The far sponsor counts a turn for each three issues of its own. Write 1 for a return before its next turn, 0 otherwise. In turns 141–156 count returns $R$ and starts $U$ of consecutive runs of returns. A start is a 1 preceded by a 0, including the comparison with turn 140. These are comparisons of ordered events. No shared time scale enters them.

## Which price works?

For integer $48\le m\le94$ there are 47 thresholds and 40 preparations, hence 1,880 comparisons. They include **1,580 distinct preparation and stopping point combinations**. In 300 cases an intake reaches one beyond the requested count, so the next threshold names the same purchase. Of the 1,880 original histories, 680 also occur in the earlier observations or the customer experiment below. The other 1,200 check additional thresholds. The counts enumerate a menu of interventions and include repeats.

**Forecast made before measuring the source prices.** For the first placement $B=2$ unless $m$ leaves remainder 1 on division by 3, when $B=1$. For the second placement $B=1$. In the first placement a remainder of 2 gives the overshoot. The prediction $U=4B$ misses all 320 first placements with remainder 1, including 200 additional cases. The larger of the last two savings resolves the ambiguity. For every $49\le m\le94$,

$$
 R=8,\qquad \frac{U}{R}=\frac{\max(B_-,B)}{2}.
$$

| Previous saving | Current saving | Starts | Comparisons |
|---:|---:|---:|---:|
| 1 | 1 | 4 | 920 |
| 1 | 2 | 8 | 600 |
| 2 | 1 | 8 | 320 |

At 48 only the current purchase was made. It suffices on all 40 cases there. On this family the saving equals the number of receipts in the intake. An observer who keeps the two intake lengths can make the prediction without buying anything. The purchases establish what those lengths can pay for.

**Control at the same worker prefix.** At 48 vary the grant and leave the detector fixed. Each entry holds in all 20 settings with priority included.

| Grant | Starts with first placement | Starts with second placement |
|---:|---:|---:|
| 0 | 4 | 4 |
| 1 | 8 | 8 |
| 4 | 8 | 8 |
| 5 | 8 | 4 |
| 6 | 4 | 8 |

The reversal at six rules out using this price ratio independently of the intervention. The [first changed return](WINDOWS.md#when-does-the-sponsor-first-see-a-change) is also predictable against the unpulsed control.

## Does the third payment do useful work?

Use the same five grants at thresholds 70, 72, 74, 76, 77, 80, 90 and 94. Add the eight unpulsed controls in [the comparison of adjacent turns](WINDOWS.md). At each of relay intakes 121–124 stop after the receipts and before service. From separate copies buy $k=0,1,2,3$ issues at the relay, then three or nine issues at one customer. Repeat independently at the other customer. Hold everyone else and pay only on refusal as before. This makes $328\times4\times4\times2=10{,}496$ purchases of each length per traversal. Each copy leaves the main release unchanged.

The relay pays $q=1+X+Y$ issues without help, where $X,Y$ count receipts from the tested worker and the other customer in that intake. The 1 is a receipt from the sponsor. For the buyer let $s$ be opening funds plus grants and receipts through its cut, less issues and one resident unit. If the relay has paid it once on this copy put $I=1$, otherwise 0. During the purchase all other issues stop. Each success consumes one unit, so the customer needs

$$
 \max(0,N-s-I)
$$

grants for $N$ issues. The [receipt check](check.py) verifies each refusal, door, matching entry and cut against the books. In 40 cases the three-issue job already costs zero without delivery. Nine issues resolve every delivery. **All 4,792 payments to the tested buyer save one grant.** No other branch saves one.

At the first six thresholds, consider an intake starting at door 0 with at least two free issues. The third issue goes to the worker. In 240 cases with the first placement the relay needs a grant for that third issue. In 120 with the second it needs none. In both cases the worker's nine-issue bill falls from nine to eight. The third issue has transferable value even where the [two-issue test](../../experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/list/click/arms/twins/exchange/visits/README.md) ignores it. Across the four cuts, allowing the relay exactly $q$ issues saves **two grants per customer in either placement**. These totals cannot explain eight versus four starts.

## Where does an early reading fail?

* At 70 through 80 in the menu above, let $W$ count intakes among 121–124 with at least two free issues. It gives 2 versus 1 and $U=4W$.
* At 90 the relay words match in all 20 pairs. Both placements give $W=2,3,4$ in 8, 8, 4 settings respectively. Prices distinguish the placements. The largest worker saving before any relay issue is four versus three, measured by the nine-issue job. This last observation is retrospective.
* At 94 every pair agrees on the four relay words **and all prices**, yet the sponsor still records eight versus four starts. The fuller signed records of the customers differ. This excludes prediction using those relay words and price lists alone.

## What calibration has been settled?

A common change of elapsed time for the same endpoints would scale both observed rates by the same factor. The [finite cross-product implication](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/SourceApertures.lean#L1481) then requires equality of the two ratios. Here they are 1 and 1/2. Regrouping is observable under any such calibration. Both counters come from one return stream. They do not establish two independent material clocks.

The grants, openings, service and copy operations are supplied. The measured ability to do a job has no independent conversion here to rest energy. A driven recurrence leaves open which released excitation would supply its own clock (OW-02 and OW-03). No calibrated propagation delay or bent bearing follows (OW-27). The same local counting rule explains the data. These are calibration results and award no benchmark credit.

## Reproduce

From this folder run the first three readers with assertions enabled. The second calls the [finite proof](recurrence.py). To reacquire with the model environment and native engine, use the last five commands. Both service traversals must agree and each reconstructed archive must equal the stored bytes after decompression.

```sh
python3 -IBS check.py
python3 -IBS timing.py
python3 -IBS calibrate.py
python3 -IB acquire.py
python3 -IB source.py
python3 -IB boundary.py
python3 -IB others.py
python3 -IB register.py
```

[Verify the extra comparison](calibrate.py) · [Acquire the boundary tests](boundary.py) · [Acquire customer records](acquire.py) · [Acquire source records](source.py) · [Verify customer bills](check.py) · [Verify the forecast and controls](timing.py)
