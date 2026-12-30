# Timing the second free payment with a separately funded echo

On the original donor-formed C release at …788043, X pays Y. Y receives X’s payment, hears its third motor tick, and then forwards the unit to Z. In a separate trial Y retires X’s incoming unit and buys the next transmission itself. Withholding Y’s grant suppresses that transmission. A six-unit grant produces a two-way echo while all three original clocks are still turning. The free flight and the repowered pulse have **identical local histories at both ends of the Y→Z ticket**. This identifies the in-transit part of the second leg under the same repeatable phase calibration used on the [first leg](../README.md).

| Source and relay budget | Y→Z flight prefixes match | Direct Z→Y reply | Source check |
|---|---|---|---|
| Any source, retirement with zero replacement | No outgoing payment | None | Both sources silent, bids unchanged |
| Formed C, one independent unit | Both endpoints | After the ten motor turns | Both sources silent, bids unchanged |
| Formed C, six independent units | Both endpoints | At turn 5 on the three motors, followed by turn 6 | Both sources silent, bids unchanged |
| Vacant or directly funded C, one unit | Both endpoints | None | Both sources silent, bids unchanged |
| Vacant or directly funded C, six units | Both endpoints | Only after contact with C | First passage is clean. The return fails the source bid |

The experiment changes the relay funding on separate copies. The positive control repeats the original unmodified flight including all three motor ledgers. Within each source preparation the receiver addresses, intake order and independently funded motors are common. Every programme reaches the identical signed cut before funding. The native intake commits X's receipt and the following third motor receipt at Y together. Y's marked incoming unit is retired after **both** entries and before any issue. On formed C, Y's prior formation is `0d08`. Its new local history through the Y→Z issue is `0c0c030c09`. Z's new history through the arrival is `3b3b3b3b0c`. Both funding arms give these same prefixes. The separately logged lab accounts distinguish Y's incoming-unit retirement and replacement, even when the compact journals agree. All shots reproduce on 14- and 18-contact collars.

## Comparing the source and controls

All three flights begin on the same physical door, …788043→…788058. Formed C turns toward …788063. The other two turn toward …788053. On the source-off work ruler their squared radii at the three successive positions are 374/288, 337/288 and either 282/288 (formed) or 361/288 (controls). The independently funded motor triples also differ. The compact X issue prefixes are `05050500` on formed C and `03030300` on both controls; Y’s formation and receipt histories differ as well.

Identical incoming speeds are possible if a common physical XY length and common transit calibration are supplied across the preparations. The records also allow first transits of **1/8 on formed C and 1/16 on both controls** at the same assumed clock periods and origins. Every eligible echo and local order passes. With a common length that choice gives the controls twice the incoming mean speed. An equal incoming speed cannot be required from these data when interpreting the different turns.

## One transit and one wait

If identical complete local histories determine the same endpoint phases on these copies, the ratio of the free Y→Z **ticket** duration to the repowered outward pulse duration is exactly one on formed C. No numerical clock graduation is needed for that equality. The earlier flight experiment timed the span from **Y receiving from X** until **Z receiving from Y**. This span includes Y's wait before it pays Z.

Use the previous example calibration in X motor periods, with all periods one, Y and Z origins 11/64 and −59/64, reciprocal signal time 1/8 on each edge, X issuing at 97/32, and Y receiving that payment at 101/32. Hold the separately bought YZ pulse to the same reciprocal calibration. Merge matching complete local station histories across the original six programmes and the new clean records. Every other bilateral and local order is strict. The exact admissible intervals on formed C are:

| Reading | Earlier records | With the repowered relay |
|---|---|---|
| Y issues its free payment | (203/64, 4) | (203/64, 31/8) |
| Z receives it | (211/64, 4) | (211/64, 4) |
| Time from Y issuing to Z receiving | (0, 53/64) | Exactly 1/8 |

Parentheses exclude the endpoints. The checker uses exact difference constraints and constructs simultaneous rational dates for every individual issue and receipt. Relay waiting alone still lets each previously published calibration through:

| Formed C dating | Y receives | Y issues | Z receives | Y waits | Second / first positional duration | Change of mean outward radial velocity |
|---|---:|---:|---:|---:|---:|---|
| Earlier Z date | 101/32 | 51/16 | 53/16 | 1/32 | 5/4 | Negative |
| Later Z date | 101/32 | 105/32 | 109/32 | 1/8 | 2 | Positive |

The signs use the [independently bought work radii](../README.md). At this calibration the dividing wait at Y is about 0.074 X motor periods. The records put Y's third tick inside that wait but do not resolve which side of the threshold the elapsed wait occupies. If either radar edge is independently established to be null, its matched free transfer has the same transit duration in that reconstruction. A massive body's speed, force, and physical distance units require their own observer evidence.

[Prospective plan](PLAN.md) · [Signed books and funding ledger](books.json.gz). Run `python3 -ISB read.py` for the exact reader or `python -IB acquire.py` in the simulator environment to reacquire every book.
