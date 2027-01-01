# Which two readings suffice?

**2a and 2b · [Preparation and purchases](README.md).** A far sponsor counts turns of three issues each. We want the number of returns $R$ and the number $U$ of starts of runs of returns on sixteen consecutive turns. Use the [service rule](../../SPEC.md#opening-and-service), the [finite calculation](recurrence.py) and the [check of the signed books](timing.py).

## The interval of validity

Write $m=5+3n+j$ with $n\ge0$ and $j=0,1,2$. Let $h$ be the relay's first door and $T$ the far turn whose reply service closes the triggering intake at the worker. Each triple sends one payment to the relay. The relay groups receipts between services. This matches the counts by payment ordinal. The worker receives in the service in which the relay pays out. No duration is assigned to a service.

For the ten selected openings, either priority and five extra grants at the worker, use column $j$ of each triple.

| Initial placement | $T-4n+h$ | $d$ | Four bits repeated from turn $T+d+1$ |
|---|---|---|---|
| First | 10, 10, 11 | 2, 2, 1 | 1010, 1010, 1010 |
| Second | 10, 11, 12 | 2, 4, 3 | 1100, 0110, 0110 |

For any first measured turn $t\ge T+d+2$, include the bit on $t-1$ and read through turn $t+15$. Then

$$
 (R,U)=(8,4\max(B_-,B)).
$$

The next triple closes the last bit. A sufficient funding is $3(t+16)$ extra units per sponsor with service through that turn, giving no credit for returns. For $t=141$, 471 units suffice and the test uses 600. The interval **5 through 100** works for every selected opening. Later windows also work for later thresholds, conditional on service, funds and capacity for the records.

### Why three thresholds settle the calculation

1. At a fixed point in the alternation, retain the six other holdings and all next doors. With the sponsor bound both sponsors always issue three. The [rule](../../SPEC.md#opening-and-service) reads no label, past entry or carried mark to decide a payment. Given the next lane these data determine every subsequent issue and receipt until the next intervention. If the far sponsor starts second include the other sponsor's first service before counting. It gives no receipt at the worker or far sponsor. The calculation uses this reduction only to predict entries in the books.
2. For each opening and placement advance to receipt four at the worker. This is far turn $7-h$ or $8-h$ respectively. The last two purchases each save one grant. After four more turns **without** intervention the retained data agree exactly. In the first placement the nonempty intakes in those four turns are at offsets 3 and 4, saving 2 and 1. In the second they are at offsets 2, 3 and 4, each saving 1. Both add three receipts. On each purchase one resident unit must stay and the worker receives nothing while issuing, proving the savings from the payment balance. Induction over four-turn repeats shifts $m$ by three and $T$ by four. Thresholds 5, 6 and 7 represent all $m\ge5$, including identical closes at 5 and 6 on the first placement.
3. At each representative, grant five on the original. The retained data after turns $T+5$ and $T+9$ agree. Direct comparison of the nine bits gives the displayed start and word. Determinism extends that word as long as service continues under the bound. Every rotation gives eight returns in sixteen turns. With a true predecessor from the repeated word there are eight starts for the first placement or four for the second. The maximum saving is respectively two or one. This proves the formula without fitting a relation between the two clocks.

### Boundary test on the executable law

[Additional records](boundary.json.gz) cover thresholds 3–7 and 95–101, 480 releases, both traversals. The failure counts were predicted using the payment rule before acquisition. The first 1,880 releases cover 48–94. The proof fills the intervening thresholds. The replay checks the same openings and contacts, including priority, the prices on matched prefixes, the full main books and the steady words.

* **At 4** both current and preceding jobs save one in either placement. The later starts still differ. The two prices cannot predict both.
* **At 101** in eight of twenty settings per placement, $h=0$ and the steady word starts at 141. Turn 140 supplies the wrong predecessor for counting the first start. Returns are eight, but starts are seven or three. The other twelve per placement retain eight or four starts. Moving the sample from 141–156 to **142–157** restores the prediction in all forty. This is a change of observation window on the same records.

## When does the sponsor first see a change?

In each of the 1,880 records compare with the unpulsed book for the same doors, placement, start and priority. Put

$$
 s=4\left\lfloor(m+1)/3\right\rfloor+4-h+
 [\text{second placement and }m\equiv1\pmod3].
$$

The first relay difference is at intake $s$ (66–129) and the first far sponsor difference at turn $s+1$ (67–130), a change from 0 to 1. The [certificate](recurrence.py) checks the first difference against the passive cycle at the three representative thresholds. At $s$ and $s+1$ the relay receives one extra payment each time from the worker. Door 0 pays the sponsor, door 1 the other customer, door 2 the worker. Here are the actual issue lists, separated by intake.

| Cases | Unpulsed | With five grants |
|---:|---|---|
| 1,560 | 0 then 1 | 01 then 20 |
| 320 | 1 then 2 | 12 then 01 |

The [reader](timing.py) also matches the first payment after the grant from the worker to the relay, then the first later payment from that relay to the far sponsor. It finds the receipt in turns 65–130, zero to two turns before the first changed bit. This checks a possible route for influence. Neither purchase on a copy sent a message down that route.

**A stronger comparison on the same domain.** Write each pair of side receipts in order worker, other customer. Let $A=(11,00,00,00)$ and $C=(10,00,01,00)$. The first $6-h$ intakes give 00. Repeat $A$ until just before $s$, truncating as needed. The remaining pairs are as follows.

| Placement | Remainder of $m$ mod 3 | From intake $s$ | Then repeat |
|---|---|---|---|
| First | Any | 10, 10, 01 | $C$ |
| Second | 0 | 10, 10, 01, 10, 00 | $A$ |
| Second | 1 | 10, 10, 11, 00 | $A$ |
| Second | 2 | 10, 10, 11, 00, 00 | $A$ |

For a pair $(X,Y)$ advance the door by $1+X+Y$ issues and record a return if they include door 0. This decoding of earlier books reproduces every complete relay word and sponsor bit through 159, including the additional thresholds. Service may end before the last reply.

## Why does counting two-issue jobs sometimes fail?

Take four repeating relay intakes with one sponsor receipt per intake and one receipt from each customer in total. The cyclic issue lengths $q=1+X+Y$ sum to six, so the door returns to its initial position and pays the sponsor twice. Let

* $W$ count the intakes with $q\ge2$,
* $G$ count triples beginning at door 2,
* $L$ count doubles beginning at door 0 followed immediately by another double, including across the cycle boundary.

Then $U=4(W+G-L)$. The [finite proof](timing.py) enumerates the ten possible ordered lengths and three initial doors. In each it counts the bits containing door 0 preceded by a bit without that door. This gives $W+G-L$ starts per cycle. It uses the adjacent pair, including the predecessor of the first measured bit.

Check repetition through turn 156 from intakes 121–124 on these earlier records. Also require a payment to the sponsor between the four observations and turn 140. The table includes repeated histories.

| Records | Releases | $G=1$ | $L=1$ |
|---|---:|---:|---:|
| Ordinary | 3,240 | 104 | 872 |
| Earlier pulses | 360 | 0 | 80 |
| Split grants | 80 | 0 | 40 |
| Visit books and sales | 680 | 0 | 0 |

The uncorrected $4W$ misses 1,096 of 4,360. In the 1,880 threshold tests use 133–136 instead to let later grants act. Both correction terms then vanish.

## Can another price on a single intake do better?

Use four unpulsed releases from the [ordinary panel](../../experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/list/click/arms/twins/exchange/panel.py), numbered from zero. Both 21 and 38 start empty, 40 starts the drive and priorities are ordinary. Starting doors are listed in order 19, 8, 21, 38, 23, 10, 3, 40.

| Row | Doors | Sponsor 40 on 141–144 | $U$ | Third mark from 19 at 40 |
|---:|---|---|---:|---:|
| 20 | 00020111 | 1100 | 4 | 1 |
| 160 | 01020121 | 0011 | 4 | 1 |
| 15 | 00020101 | 1010 | 8 | 2 |
| 155 | 01020111 | 0101 | 8 | 0 |

At each matched ordinal take a joint entry consisting of earlier total relay issues, both side arrivals, the complete issue list at 23, earlier returns at 40 and its current return bit. At ordinals 121–124 include the full price lists at both customers for both lengths. For **each** ordinal through 160 the first two entries as an unordered pair equal the last two. The [check](timing.py) compares the joint entries, preserving multiplicities.

Consequently every sum of arbitrary functions of one such entry, even allowing a different function at each ordinal, gives equal totals on the two pairs. True totals are 8 and 16. One absolute error must be at least 2, attained by always predicting 6. Two adjacent bits suffice by the definition of a start. This restriction on additive prediction excludes neither memory nor independent reports. The third carried mark alone separates the two groups here. Repeating with both sites occupied (3, 168 against 13, 138) leaves unmatched entries at 3 and 4. Only the first quartet proves the full obstruction.

## A gap that can be read locally on this sample

In the [160 earlier sales](../../experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/list/click/arms/twins/exchange/visits/README.md) choose visits to door 1 in intakes 2–157. Let $j$ be its position from zero in the issue list and put $C=X+Y$. The difference in sponsor turn counts between the door-0 payments enclosing this visit is

$$
 3-C-[C=1,\ X=1,\ X_{\rm previous}=1]+[C=2,\ j=2].
$$

The simpler $3-C$ misses 200 of 12,576 visits. The formula with the two corrections agrees on all of them. It uses this family of arrivals. For other openings the [next intake can matter](../switch/transit/intake/dial/radar/inquiry/gateway/VISITS.md). A gap in turns does not specify a propagation time.
