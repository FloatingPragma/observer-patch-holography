# How regular can both observers' clocks be?

**2b · Level-indexed repair v0.1 · bounded Level 202 · seed 1486.** Count only signals that 40 sends directly to 23. If those departures are evenly spaced, then four receipt ticks at 23 take **more than 50% longer** in one part of the journal than in another. If the departures themselves vary, the same records give a bound on the combined variation. Waiting and flight times are free throughout.

[Work test](THRESHOLD.md) · [Six intake orders](../../../../../../../relay_work/SPANS.md) · [Two-clock theorem](../../../../../TWO.md) · [Exact replay](spread.py)

## Two intervals on 23's clock

Let $L_i$ be receipt $i$ at 23. Let $P_j$ be 40's $j$th issue **to 23**, every third issue in 40's book. Read the same 378 histories with at least five extra units in the work test. Write $i=14+6n$ and $j=11+4n$ when 38's local cut has $19+6n$ entries. Otherwise increase $i$ by five and $j$ by three. The matched payments and local orders give

$$
L_{10}\prec P_8\prec P_{11}\prec L_{14},\qquad
P_j\prec L_i\prec L_{i+4}\prec P_{j+2}.
$$

Thus four receipt gaps contain three full departure periods. Another four fit inside two. The ratios of greatest to least gap among the indicated receipts and among the indicated departures must have product **above 3/2**. One may give successive issues within a cycle gaps of $\epsilon,\epsilon,3-2\epsilon$ in arbitrary units, making their ratio unbounded while keeping every period equal. The comparison still holds. It uses repeat departures to the same neighbour, which the two observers can identify.

Using **all** issues at 40 gives a different bound. Receipts 10–14 surround issues 22–32. Two receipt gaps beginning at $i+2$ fit inside two issue gaps. Thus the longest receipt gap exceeds $10/4$ times the shortest issue gap, and the shortest receipt gap is below the longest issue gap. For the complete journals the product of the two spreads must exceed **5/2**. Both spreads cannot be below $\sqrt{5/2}$. For each of these 378 preparations no larger lower limit follows from its recorded order alone. See the [outgoing comparison](OUTGOING.md) for a test that is insensitive to intake priority on its panel.

## Change the order of entry at 23

Repeat on the separate [168 histories](../../../../../../../relay_work/spans.json.gz) with six extra units. Read each row as a **strict lower limit** on a product of two spreads. One is always over 23's receipt gaps. The other is either over all issue gaps at 40 or over its direct departure periods to 23. The first comparison uses just the first 14 receipts and 32 issues, all in the causal past of the first intervention. The other two use the full recorded windows. These are separate fits.

| Where 40 comes in 23's intake order | First grant at 38 | Histories | Before intervention, all issues | Full, all issues | Full, direct periods |
|---|---|---:|---:|---:|---:|
| Before both 10 and 38 | Any | 56 | 3/2 | 5/2 | 3/2 |
| After 10, before 38 | Any | 28 | 3/2 | 2 | 3/2 |
| After 38, before 10 | Any | 28 | 7/6 | 91/60 | 26/21 |
| After both | At least two | 40 | 7/6 | 91/60 | 26/21 |
| After both | Zero or one | 16 | 7/6 | 77/51 | 11/9 |

The 168 preparations give 72 distinct sets of eight signed books, twelve for each order.

## Why the limits are sharp

Match every working issue to its receipt by directed door and ordinal. Within these eight journals all paths into or out of 40 use 23. For each receipt at 23, identify the last selected issue at 40 proved earlier and the first proved later. Missing endpoints give no restriction. These brackets retain paths through intermediate workers because any such path must still cross that same link.

For each row the checker finds two witnesses. A set of $d$ receipt gaps surrounds $g$ selected issue gaps, forcing the maximum receipt gap above $H=g/d$ times the minimum issue gap. Another set fits inside issue gaps at ratio $U$, forcing the minimum receipt gap below $U$ times the maximum issue gap. This gives the strict product limit $H/U$.

To show that no stronger limit follows from those orders, place the selected issues one unit apart. Allow receipt gaps in $[U,H]$. Starting at the first receipt, intersect its closed bracket with the possible dates. For each next receipt move the lower endpoint forward by $U$ and the upper by $H$, then intersect with its closed bracket. Every interval remains nonempty. Each point in the new interval has a possible predecessor, so a weak assignment exists. Extend it to the remaining finite events in order and add arbitrarily small multiples of a topological ranking. This restores strictness and approaches the stated limit. The ranking is a mathematical witness, never a clock.

The [7/5 limit](SPANS.md#a-sharp-duration-bound-within-one-run) concerns a smaller selection of gaps. The limits here use more of the journals and depend on the ordering of entries at intake. Uneven service can produce them with fixed transfer. They constrain calibration without establishing a gravitational effect.

Run `python3 -IBS spread.py` for the six orders and `python3 -IBS threshold.py` for both panels.
