# Two neighbours turn a signal using delivered clock marks

**2a and 2b · Level-indexed repair v0.1.** On the bounded Level 202 opening, observer 0 can give the same account of two releases through settlement when both branches get equal funding. Change how the neighbours split the same budget and **the 65th payment from observer 3 carries credit 117 in one release and 116 in the other**. The ordinary payment word at 0 through that receipt still agrees. The delivered date matters.

The neighbours use these dates to rotate a pattern of four measured signs. Each reads its own book. Neither reads the other's private branch records. In the [earlier experiment](../README.md) the operator supplied a list of equally frequent inputs. Here a **single release** produces the four patterns twice each. The experimenter still supplies the apparatus, initial relative timing, counting convention and local funding operations.

| Quarter turns | Opposite pair agrees | Adjacent pair agrees | Each of the four signs reads 1 |
|---:|---:|---:|---:|
| 0 | 4/8 | 8/8 | 4/8 |
| 1 | 4/8 | 4/8 | 4/8 |
| 2 | 4/8 | 0/8 | 4/8 |
| 3 | 4/8 | 4/8 | 4/8 |
| 4 | 4/8 | 8/8 | 4/8 |

These are exact counts on the X+ preparation below. The local operation also moves each pattern individually on **1,024 of 1,024** comparisons across eight openings, four turns, eight starting contacts, two door orientations and two placements. The frequencies are periodic. Repeated contacts are dependent.

[Why the frequencies occur and how one reader measures direction](COUNTS.md) · [Which quantum comparisons survive?](CALIBRATION.md) · [Delivery from contact 85 through 108](DELIVERY.md) · [New records](local.json.gz)

[One-unit phase measurement](SINGLE.md) · [Why one qubit misses the intermediate readings](SIZE.md)

[A continuing five-question experiment](phase_table/README.md) changes the second reading while leaving both reference signs fixed. [Two earlier strips at H](phase_table/BENCH.md) predict the changed arrival date and P’s work savings. In a [separate eight-station experiment](leaf_order/README.md) a different choice of first door reveals a swap that both reference books miss.

## What P and H see

Use an induced tree of ten working registers on Level 2 and on the bounded Level 202 patch. Other doors pay a collector. Each line denotes a reciprocal contact. A branch includes its near station and one outer neighbour.

```text
outer — A — P — H — C — outer
            |   |
            B   D
            |   |
          outer outer
```

| Placement | P, H | A, B near P | C, D near H |
|---|---|---|---|
| Level 2 | 0, 33 | 7, 65 | 96, 38 |
| Bounded 202 | 0, 3 | 5, 7 | 8, 10 |

These are compact slots. The [Level 2](arms2.json.gz) and [Level 202](arms202.json.gz) charts include triangle names and lanes. Choose the outer neighbour on the next cyclic door after the buyer, or on the preceding door throughout. Every hand points towards its buyer, and P and H initially point to each other. All masks are blank. Start with one unit at each register and **1,024 extra at each buyer**. Each can afford one full turn of its doors per exchange throughout the comparison, since the partner repays one unit. Neither knows a global time.

Number exchanges by P's payments to H, matched by ordinal. H receives payment $j$ before making its own $j$th triple of issues. Its return is P's $j$th direct receipt from H. Each buyer scores the replies arriving after its own triple and before its next. At either buyer, count the returns from a specified branch over four exchanges. **One return gives bit 0, two give bit 1.** Read the four bits in order A,C,B,D. Compare A with B for the opposite question and A with C for the adjacent one.

In each comparison block take eight non-overlapping four-exchange readings starting at exchanges 16, 21, 26, 31, 36, 41, 46 and 51, relative to the beginning of the block. This samples every residue modulo eight once. The initial X+ readings on both placements give **0001, 0010, 1101 and 1110**, twice apiece. In the first acquisition even the run with no later grant produces the same census in all five blocks. Starting every fourth exchange sees only two patterns. With no initial offsets, all four branches agree and only 0000 and 1111 occur. The clock and the preparation matter.

## The operation

A fixed pulse got the table right on X+ and missed the first individual rotation on **all eight** matched readings. The [two-stage control](local.py) instead uses the correspondence between the buyers' clocks.

1. **Listen.** On the $j$th direct receipt each buyer learns the other's latest credit $r_j$. Then $r_{j+1}-r_j-1$ counts how many of the other buyer's two branches replied in exchange $j$. The subtracted payment is from the buyer itself. The sum initially conceals which branch paid.
2. **Probe.** After 64 exchanges give each branch four units. Give one near and three outside on A and C, two at each end on B and D. This advances A and C by two positions and leaves B and D fixed after a short transient. The change of the partner's sum identifies the moved branch. Subtraction gives the other branch. The [short version](COUNTS.md#one-new-sum) needs just one new sum to order distinct candidates.
3. **Turn.** After a further 32 exchanges each buyer compares its own current return words with the partner's earlier ones. P advances A to the old C timing and B to the old D timing. H advances C to the old B timing and D to the old A timing. Each advance costs four units, distributed between near and outer stations according to the measured lag. The buyers need no ticket, hidden phase or named preparation as input.

Repeat four times on the same release. The first scored block starts at the opening and each later one 96 exchanges after the preceding start. Each operation uses 32 granted units, including the probe. It rotates the **actual return words** over all 43 checked exchanges of the next block, hence each four-bit reading at its matched position. Old entries remain in the journals. No new opening, sign overwrite or common elapsed-time conversion is involved.

The laboratory supplies each local controller and its ability to fund the two stations of each branch at a chosen contact. The controls depend on local records, but the transmission and production of the grants are outside the experiment. The [classical explanation](CALIBRATION.md) predicts the same results. No autonomous quantum phase, physical second, excitation energy or universal probability law follows.

## Replay

Run these two independent readers with assertions enabled. They reconstruct every payment and carried date through settlement. The second also checks each paid correction against later individual replies.

```sh
python3 -IBS check.py
python3 -IBS check_local.py
```

For native reproduction with NumPy and a C compiler run `python3 -IBu` on [acquire.py](acquire.py), [poles.py](poles.py), [probe.py](probe.py) and [local.py](local.py) in that order. Each checks both service traversals and compares with the stored records. The local acquisition repeats the whole experiment with the shortened decoder. The two earlier controls have [eight equally funded openings](poles.json.gz) and [new pulse words](probe.json.gz). The chart files store both priority orders. The subsequent records use the default order. The digests in [check.py](check.py) cover decompressed JSON. Each word is hex, and the two front arrays give the latest partner credit at every buyer receipt.
