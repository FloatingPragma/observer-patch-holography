# Can observer 0 tell screen sizes apart?

Observer 0 sent its first question when its own book showed nine incoming payments. At level 4 it read the reply on credit 97. At level 5 it had to wait until credit 199. A second question, sent six credits later, elicited a second reply six credits later in each world. **The round trip distinguished these preparations. The spacing of the pulses did not.**

## 2b · Which records can the observers compare?

We mounted the same two beacons on the first original icosahedral face of each complete screen. The caller occupies the lane-zero triangle touching the first fivefold corner, the responder the lane-zero triangle touching the second. Each beacon reads its own incoming payments. A question or answer is a distinct persistent marker carried by ordinary payments. The responder needs a delivered question to issue the corresponding answer. Here are the first credits bearing each marker. Each pair of numbers belongs to one observer's clock.

| Whole screen | Caller sends questions | Responder receives questions | Caller receives answers | First round trip in three-credit batches |
|---|---|---|---|---:|
| Level 1 | 9, 15 | 10, 16 | 13, 19 | 2 |
| Level 2 | 9, 15 | 16, 22 | 25, 31 | 6 |
| Level 3 | 9, 15 | 28, 34 | 49, 55 | 14 |
| Level 4 | 9, 15 | 52, 58 | 97, 103 | 30 |
| Level 5 | 9, 15 | 103, 109 | 199, 205 | 64 |

The recorded elapsed credits on the caller's clock are 4, 16, 40, 88 and 190. Taking their ceiling in units of three credits gives the last column. The counted working-door distance was calculated separately, after fixing the beacon protocol. Each query and each reply has a matched chain of native paid tickets. Each hop has a sender, side, directed ordinal and corresponding receiving entry. [Preparation](PLAN.md) · [Raw endpoint books and paths](tickets.json.gz)

**What makes the comparison work.** The screened geometry, enrollment of the two corner beacons, fresh marker protocol, prepared funds and ordinary service are supplied. We chose a finite opening in which each working register can pay on all three doors on its first 72 visits. A register with D paying neighbours starts with 4 + 71(3−D) units. This suffices even when it issues before its first receipt. With all doors paid, a marked packet advances at most one working edge per half-visit, and can advance one along each available path. Between successive visits an observer receives D payments. For two even-lane endpoints at working-door distance d, the first answer arrives on the caller's credit

    launch + (d−1) D_caller + rank

where rank runs from 1 to D_caller in the caller's local payer order. The 2d issue/receive halves in the prompt round trip give d such batches. Only the receipt dates in the table are observer time. Seventy-two visits is a computational bound on the mounted preparation. The run checks that every working register really issued 72 times on each door. Each level uses the same whole-screen graph for its six conditions. The starved control changes the opening budget. Different funding, a differently chosen respondent or a different courier may change the reading.

**Controls.** A one-batch wait at the respondent postponed both answers by exactly three caller credits at every level. Reversing the payer priorities altered the first prompt return to 15, 27, 51, 99 and 200 respectively while preserving every batch count. Muting the answer still delivered the questions. Starving all sites of spendable surplus eliminated both clock advances and receipts. With the closest even-lane *two-payer* responder instead, the same six-credit emission interval yielded four responder credits at all five levels. These comparison sites border collectors, and none is directly adjacent to the even-lane caller. Finite funding and local clock rate matter to an interpretation of the timing.

### Removing the extra funding

After the registered controls, we ran the same two beacons with the ordinary **four-unit opening at every working register**. The first reply reached 0 on the same credit at every level. The level-sensitive first reading therefore survives removing all compensating reserves on these five preparations. The second reply provides a check on how far that inference extends.

| Whole screen | Caller sends | Responder hears, four-unit opening | Caller hears replies, four-unit opening |
|---|---|---|---|
| Level 1 | 9, 15 | 10, 16 | 13, 19 |
| Level 2 | 9, 15 | 16, 22 | 25, 31 |
| Level 3 | 9, 15 | 28, 34 | 49, 55 |
| Level 4 | 9, 15 | 52, 61 | 97, 109 |
| Level 5 | 9, 15 | 103, 109 | 199, 208 |

At level 4 the second question followed a 32-contact paid chain. The first used 30. Observer 0 could detect the difference within a single history: a six-credit emission interval produced a twelve-credit return interval. At level 5 all four first-arriving chains still used 64 contacts, but the return interval changed to nine. This is a measured variation of packet timing on fixed screens. A physical frequency shift would require a source and detector independently identified with the optical channel. These five runs use the same hand seed (1477) and beacon placement as the primary run. With four independent changes of the opening hands (seeds 0 through 3), first replies varied from 97 to 100 at level 4 and from 199 to 208 at level 5. These measurement ranges stayed disjoint across these preparations. At level 5 with seed 3, both reply flags reached observer 0 in the **same ticket at credit 208** even though the two questions were emitted six credits apart. Counting marker bits as independent optical cycles would change what this observer actually measured. [Four-unit endpoint books and causal paths](stock-four.json.gz)

## What carries to Level 202?

**A positive reading inside the true chart.** With an additional short baseline between physical registers 0 and 2, observer 0 issued on 9 and 15, register 2 received on 10 and 16, and the returns reached 0 on 13 and 19. Muting removed both returns. For eight issue/receive cycles the physical radius-17 neighbourhood of the two endpoints contains their causal past (431 triangles before padding). A payment can carry an influence at most one edge per half-visit. Every local contact, native collector and priority within that past comes from the physical Level 202 chart. This test uses a uniform opening hand of zero and ascending payer priority, and passes both directly through v0.1. The chip count suffices for all doors on these eight visits. It is a finite-prefix calculation for this preparation on the whole screen. The two nearby pulse intervals agree with level 1. [Physical Level 202 records](local-202.json)

**A bound for the far beacon.** In the same base face of a level n sphere let N = 2ⁿ. In the unperforated triangle graph the unique shortest route between the two corner homes has 2N−2 edges. To see why it is unique, assign each original vertex a value N except A at zero. Interpolate linearly in the integer subdivision of each face. To each little triangle with minimum m assign height 2m for a unique minimizing vertex and 2m−1 for two minimizing vertices. Assign 2N−1 to a constant triangle. Across every edge the height changes by at most one. It starts at 0 and ends at 2N−2. A route attaining that bound must raise the height at every step. It cannot cross an original edge incident at A, where the heights on its two sides coincide, or cross the opposite edge, where it would exceed the final height. It therefore stays on the initial face.

Repeat the argument with B at zero to obtain the opposite height. In face coordinates A=(0,0), B=(N,0), C=(0,N), the sum of the heights on the rising or falling triangle above base cell (x,y) is 2N−2 + 2y. A shortest route must have height sum 2N−2 throughout. This forces y=0, with exactly one triangle on that strip at each successive height. Alternating the lanes realizes this even-length route between the specified lane-zero homes of the unperforated graph.

At level 5 the falling triangle above (17,0) has physical address 396. It is an unprotected collector. The bare route predicts 62, while the journals give 64. The same triangle has physical address 396 at level 202 and the complete-screen collector recipe still absorbs there. Removing it destroys the unique route of length 2N−2. Every surviving route between the two lane-zero stations has even length. Hence **any fresh reply from the far corner in the fully paying Level 202 preparation takes at least 2²⁰³ caller batches**, if it arrives. This lower bound does not assert the existence of a globally funded run of that duration, equality, or numerical seconds or metres. There is no far-corner Level 202 run in the archive. During the eight local cycles in the positive test, the distant original-corner responder could not yet have returned a newly armed reply even if it had also been enabled. A short book consistent with such a large level is also consistent with many smaller levels. [Geometry and physical replay](physical.py)

## Implication for cosmology

The nearby beacons at Levels 1 and 202 give the same first two return dates on the registered setups. [Level 202 local endpoint records](local-202.json) A larger baseline between two independently enrolled original corners adds a size-sensitive comparison. The ordinary [reception theorem](../README.md) still allows eventually hearing a responder in the same finite working component on an indefinitely advancing caller clock. A long wait for a fresh answer supplies a transit delay. To turn either observation into a horizon area or cosmological redshift requires a physical signal, identified sources and calibrated clocks, plus the link from their measured reception history to the capacity in the [vacuum theorem](../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/ObservedSphere.lean). That implication remains open on this law. No Earth redshift, expansion rate, shell area, P or horizon relation enters these acquisitions.

The [two-clock radar test](radar_lapse/README.md) uses the responder’s own waiting time to predict its next pulse spacing from the first echo. On whole Levels 2–5 the far beacons rule out one jointly calibrated static interpretation.

## Replay

```sh
python3 -I -S -B check.py
python3 -I -B acquire.py
python3 -I -B physical.py
```

The first command reads the three archives with the standard library. The other two reproduce their contents with NumPy and a C11 compiler, checking each ticket against both native journals. The experiments reserve enough tape for the bounded prefix and call the unmodified ordinary service. Their marker controllers only arm fresh outgoing labels after the specified local receipts.
