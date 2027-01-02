# Eleven postings with the launch hidden

**2a · OW-03/30.** Give observer 32 eleven consecutive entries from inside the repeating stretch. Hide the starting point, all clock marks and even the names of the two payers. Keep which receipts came from the same payer. For the seven starts on [opening 1744, setting two](README.md) this is enough to predict the [work saved](../TWO.md). Ten entries sometimes leave two answers. The result holds for **every allowed payment date** in the finite argument below.

## A second measurement

Take the blank and the fully paid pair. Ignore the payers. At 32 both cases give exactly the same endless pattern of signs up to rotation. At 33 they are identical even in launch order. If the two local origins are unknown, neither book of signs taken separately can distinguish the preparations within this regime.

Now let 32 distinguish its two incoming contacts. Use $a$ for 21, $b$ for 25, and a dash for each outgoing payment. Call two consecutive receipts a double. Start at a double and look up to the next double. There are two possibilities for the gap between their starts.

* **Four or eight postings.** The preparation saves one grant.
* **Twelve postings.** Ignore the order inside the double. Read just the next four isolated receipts in two pairs.

| Preparation | First pair | Second pair | Equal at corresponding positions | Work saved |
|---|---|---|---:|---:|
| Blank | $a,b$ | $a,b$ | 2 of 2 | 0 |
| AB or BA | $a,b$ | $b,a$ | 0 of 2 | 2 |

Each pair contains one receipt from each payer. The second alternating pair changes by half a turn relative to the first. Comparing corresponding positions detects this reversal even if the two contact names are exchanged. No alignment with 33, launch stamp, Fourier transform or assumed probabilities enter the decision. For instance, after one double the blank gives `a-b-a-b-`, the pair gives `a-b-b-a-`. This also discriminates them under reversed receipt priority. [The 60° per grant](README.md) concerns a **different** phase, the first harmonic of the full signs relative to launch.

The one-position statistics of each pair agree exactly if both positions have equal weight. Knowing which position was sampled can reveal more. These are observed classical records. There is no inference of a quantum superposition, a Born sampler or a constraint on all measurements.

## Why eleven is sharp

Write D for the two receipts in a double in either priority. The [finite check](relative.py) finds exactly these repeating words up to rotation, with the letters fixed to their payers.

| Saving | Twelve postings |
|---:|---|
| 0 | `D--a-b-a-b-` |
| 1 | `D--D--a-b-` |
| 2 | `D--a-b-b-a-` |

Take all twelve rotations and both priorities of each line, also allowing a consistent exchange of payer names. The sets of eleven-entry prefixes for the three savings are pairwise disjoint. Match the received snippet to the unique line. Ten postings can give `-ab--a-b-a` from either of the first two lines even at fixed priority and fixed names. This is a minimum for this particular instrument with arbitrary starting position. The double-to-double explanation may take longer to read.

The [cycle proof](README.md#why-arbitrary-payment-dates-work-on-1744) reduces every allowed history to seven cycles once the transient ends. At every one of their 98 possible service positions, reconstruct the payers from the doors actually reached by 21 and 25. Check the table under both priorities. The projection drops no information needed for this comparison. There must still be enough release stock and eleven postings wholly in the periodic regime. The instrument cannot tell from a short snippet alone whether it was handed such a window.

## Direct checks and limits

On the [first archive](books.json.gz) take the later 48 postings. On the [arrival archive](arrivals.json.gz) take postings 241–288. Every one of the 38 overlapping eleven-entry snippets on each of the 150 setting-two releases at 1744 gives the correct price. There are 8 blank, 88 one-grant-saving and 54 two-grant-saving cases. These are **retrospective** comparisons on the same openings. They share records with the earlier forecasts.

Change the loading time at 0. All snippets give the right price on only 18 of 42 releases at setting one and 24 of 42 at setting three. At 519 under setting two, the dictionary gives no reading on the blank or A and gives zero even on AB. This detector and its calibration depend on the preparation and opening.

Run `python3 -IBS read.py`, `python3 -IBS arrival.py`, `python3 -IBS cycles.py` and `python3 -IBS relative.py`. The earlier checks establish the signed pages, the prices and which cycles are reachable. A period tied to independent rest energy and a wavelength of that mode remain open.

## Remove the need to select a repeating stretch

**For those seven preparations cleared before launch, 34 consecutive postings anywhere inside the discharge suffice.** This includes the beginning and the final depletion. Use setting two, either priority, the same seven preparations and any integer $n\ge16$. No later additions at 34 or 37. [Other single grants](doors/README.md) can defeat this reader. The observer needs to know the test protocol and that its entries are from this release. It needs neither a launch count nor the value of $n$.

The eleven-entry rule can fail near either end. Even the **last 33** entries agree for B and AB, despite savings of one and two. In ordinary priority both end in

    -ab--a-b-ab--a-b-a-b-b-a-b-a-a-b-

The [second checker](anywhere.py) constructs all possible length-34 snippets. Identify each snippet with its global exchange of $a$ and $b$. There are **70, 216 and 77** possibilities for savings zero, one and two respectively, with no overlap. That proves a fixed dictionary suffices. The shared suffix proves the minimum. These counts concern the stated instrument, which omits outgoing door identities.

**Why this covers arbitrarily long releases.** Start with $n=16$. Follow the projection through the first repeated configuration, this time also keeping the actual surpluses at loaded sources. They suffice for three issues on every required turn through this first cycle. The fourteen visits of the cycle consume a net six units at each source and append twelve postings at 32. The other surpluses, next doors, lane and posting offsets return exactly.

Increase $n$ by one. Each loaded source now has six extra units through the same opening segment. It can make all the same payments. One additional cycle at the repeated configuration uses exactly the two increments. From there the old continuation is legal with the original balances and doors. The signed book at 32 is therefore a fixed prefix, a twelve-entry block repeated $n-15$ times and a fixed suffix. This argument iterates. The record of carried time stamps need not repeat.

Enumerating one through five copies suffices. At five copies no length-34 snippet can span the entire repeating section, and every internal offset and either boundary already occur. The independent pages at 23 and 41 match the entire predicted books of signs and incoming contacts from 16. Across the 42 archived releases there are 12,054 overlapping length-34 windows. This check is retrospective. A future intervention could still change the eventual job while leaving an earlier snippet intact, which is why this result requires the preparation to be finished.

Run `python3 -IBS anywhere.py` after the checks above.
