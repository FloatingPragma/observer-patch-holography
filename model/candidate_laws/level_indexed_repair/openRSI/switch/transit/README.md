# How much can a tick at B or W vary?

**2b · Level 2 and bounded Level 202 · OW-26 and OW-27.** At B, one interval between receipts contains an entire interval at W. Later, eight intervals at W contain 23 at B. Even this one experiment excludes every fixed ratio of the two receipt clocks. With funding tested at both ends, **at least one reader's longest interval must exceed 23/8 times its shortest**. Every larger common cap works when the comparison requires only the recorded order. Each reader may have its own unit.

[Proof for any two clocks](TWO.md) · [Echo test and travel ambiguity](ECHO.md) · [Replay](read.py) · [Source and work measurements][source]

## One train, two incompatible ratios

Use the [passive extension][source]. Place U,B,W,D at 33,0,7,4 and attach E at 67 to D. After priming, fund U one unit at a time with clearance between grants. Each reader starts counting receipts after priming. Match issues and receipts by ordinal on their directed contact. With either inlet priority the books give the following chains.

| Grant | Consecutive payments after the grant, labelled by local receipt |
|---|---|
| 11 | U → B[5] → W[2] → D[1] → W[3] → B[6] → collector |
| 66 | U → B[29] → W[11] → D[4] → W[12] → B[30] → collector |

Each onward payment is issued after the receipt at its tail. B[6] precedes B[29] in B’s own book. Thus
$$
 B[5]\prec W[2]\prec W[3]\prec B[6]\prec B[29]\prec W[11].
$$
One B gap exceeds one W gap. Eight W gaps together exceed 23 B gaps. Neither comparison uses the duration between grants or a scheduler clock.

Repeat from the same primed doors, funding D. On grants 5 and 53 we find
$$
 W[3]\prec B[1]\prec B[2]\prec W[4]\prec W[27]\prec B[10].
$$
Now eight B gaps contain 23 W gaps. This second train repeats a shorter cycle. To use only the two full tours, keep the first experiment, move E to 38 at U and fund D. Grants 41 and 96 give
$$
 W[18]\prec B[7]\prec B[8]\prec W[19]\prec W[42]\prec B[16].
$$
The conclusion holds either way if the same clock bounds apply on both trains.

## What follows about calibration?

Give B and W separate positive lower bounds $m_B,m_W$ on a tick in comparable units. Allow upper bounds $K_B m_B,K_W m_W$. Require strict order for the matched events, with free clock origins. The inclusions imply
$$
 8K_Wm_W>23m_B,\qquad 8K_Bm_B>23m_W.
$$
Consequently $K_B K_W>(23/8)^2$. The [two-clock theorem](TWO.md) proves sufficiency as well, when the lower bounds are free. One rigid reader therefore needs the other to allow a factor greater than $529/64$. For the first train alone the sharp product threshold falls to $23/8$.

The counts also constrain proposed time readouts on the two observers. In the first train the measured durations on B[5–6] and W[2–3] must have one ordering, with the opposite ordering on B[6–29] and W[3–11]. A change of fitted origin cannot help. This is a test of a common conversion on these records. It attributes no part of the variation to gravity.

## Controls and scope

Read all 48 five-reader trains from the [archive][books], each with 144 single grants. U and D take separate turns as buyer. Use both positions of E, all six layouts and both priorities.

* **Only B and W's matched payments.** For each enclosing reader count the largest number of the other reader's complete gaps strictly inside an interval, divided by the enclosing gap count. In order B,W the maxima are $(1,23/8)$ on eight trains and $(23/8,1)$ on twelve. On the other 28 the values are $(1/2,20/7)$ or their reverse. The placement matters. [Door order](ECHO.md) determines whether a direct payment can take a detour and still return.
* **Also use the supplied clearance between successive grants.** A single mobile unit then orders the entire train. All 48 give $(1,23/8)$ with U funding, or the reverse with D funding. For each train the reader constructs strict dates twice, fixing each clock in turn, and adds the dates to realize a common spread below 2.8751. All unpriced events fit between the dated receipts in grant order. The same upper construction works with clearance order withheld.

Run `python3 -IBS read.py`. This checks the source replay, both local books, all maxima and the date constructions. Trials sharing a tour or priority are dependent. No hypothesis here requires a constant flight time, identifies work with range or compares proper volumes. [The direct echoes](ECHO.md) give a separate test under repeatable travel and handling.

[source]: ../../../experiments/tidal_shape/reply_area/extension/README.md
[books]: ../../../experiments/tidal_shape/reply_area/extension/books.json.gz
