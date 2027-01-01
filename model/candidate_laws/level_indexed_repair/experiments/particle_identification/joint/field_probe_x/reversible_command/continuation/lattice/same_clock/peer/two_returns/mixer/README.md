# Two fair readings at H reveal a relative phase

**2a and 2b · Level-indexed repair v0.1, two bounded Level 202 placements.** H receives a payment on half the trials at each of two selected points in its book. In one preparation the two answers **always agree**. In the other they **always disagree**. H obtains this result from its own payments after P starts to run short.

We also used one H answer and eight changes in the cost of a job at P to [predict the arrival of later signals and the cost of work at D](LATER.md). All 128 reported returns and all 64 price differences agreed. The two tests share the same opening, local clock readings and branch responses.

[Predictions by stage](PLAN.md) · [First 48 releases](books.json.gz) · [32 further releases](second.json.gz) · [Independent reader](read.py)

## The apparatus

Keep the doors of the [two return branches](../PLAN.md). The slow branch is S with leaf X. The fast one is F with leaf Y. P feeds both. D also feeds F. H receives no direct payments from either branch.

| Placement | P | H | D | S and X | F and Y | H's other registered reader |
|---|---|---|---|---|---|---|
| First | 662994 | 662999 | 663006 | 662829, 662830 | 663005, 662980 | 662996 |
| Second | 1728332 | 1728345 | 1727676 | 1728335, 1728330 | 1727667, 1727670 | 1728350 |

Start P with 28 units, H and D with 321 each, the four branch stations with one each and every other stock, hand and label empty. No source pages form. P counts full groups containing one receipt from H. H counts its own consecutive triples of outgoing payments. For group j it records whether P paid since the preceding triple and before triple j. This defines a negative answer even when no receipt arrives. During full funding each H turn contains one P payment. Their agreement is verified at the preparation stops. H can still count when P misses. No elapsed time per turn is assumed.

A two-letter instruction specifies the preparation. After group 8 put two units at F or Y. After 16 put one at S or X. For example FX funds F then X. Two further settings of the first letter let us test ambiguities in P's reading. **V** gives one to F and two to Y. **W′** gives just one to Y (key W in the archive). After 28 change only P's funding and continue ordinary service to settlement. The choices, copies and counts of trials are laboratory inputs.

## What H can tell from one payment

In the first experiment both branches have unchanged distributions of **whole payment sequences through group 28** when comparing FS and YX against FX and YS, once each. P can already tell the four possibilities apart by comparing the two incoming streams. H has the same early record on all four, including the marks delivered by its other reader.

After group 28 add nothing at P on the first placement or three units on the second. H's answer at group 44 is **yes, no, no, yes** in the order FS, FX, YS, YX at both placements. The two detector settings were chosen by the local payment calculation before running the releases. P pays H through its second door at the first placement and its third at the second. Interchanging the additions gives 1110 and 1111. Giving one unit at both gives 1111 and 1000. A comparison ignoring those differences between detectors fails.

The response has a simple price. Once P runs low, the number of doors it can pay depends on the order of the deposits from S and F. An additional seven units buy one complete eight-group turn at P. Add seven to either budget and every subsequent H answer repeats eight groups later, over the 52 available comparisons per history. H reads 1001 at group 52 on the shifted copies.

## Give P its entire early history

The first experiment left a shortcut at P. For the second, compare FS and VX against VS and FX. Here F and V **really are different preparations**. Replacing F by V keeps P's payment word through 28, even on each matched copy. With 21 additional units at P, it also keeps that word through 52 and every measured P bill. Replacing Y with W′ gives a separate control with the same property.

We checked the stronger statement for FS, VS, FX and VX. Take any one station in either placement. Give it its entire local sequence on the +21 copies, the amounts and positions of its grants and even both reader marks carried by every incoming payment. The distributions in the two equally counted preparations match through P's groups 28 and 52. The check covers 39 then 56 active stations on the first placement and 37 then 57 on the second. These are comparisons of prefixes on copies at the indicated stops. The two registers' delivered marks are archived. The additional incoming marks at other stations are reconstructed in the payment replay.

Now choose **zero** additional funding at 28. H reads the following bits on the same four preparations. All times refer to H's outgoing groups.

| H | Reading | FS | VS | FX | VX |
|---|---|---:|---:|---:|---:|
| 662999 | Group 31 | 1 | 1 | 0 | 0 |
| 662999 | Group 54 | 1 | 0 | 1 | 0 |
| 1728345 | Group 35 | 1 | 0 | 1 | 0 |
| 1728345 | Group 53 | 1 | 1 | 0 | 0 |

Either question alone returns 1 once in two on each preparation. Equality distinguishes them perfectly. H also has an earlier, weaker distinction. Group 44 on the first placement gives 1000, group 40 on the second gives 1110. Adding seven or fourteen units at P shifts both questions and the earlier distinction by eight or sixteen turns.

**What remains distinguishable.** The combined P and D histories already identify all four cases before H reads them. The local payment calculation predicts the full result. Matching every individual book is therefore insufficient to establish indistinguishability for observers who can pool their histories. This is a physical second reading of payment phase, with a classical explanation. There is no inference of a quantum phase from these two bits alone.

## Why the extra question matters

On separate copies P buys 360 issues with all other stations held, requesting a fresh unit only when required. Every opening requires 357 fresh units at group 28. With 21 more at P, that price becomes 336. It rises to 343 at group 36 and 357 at 52. The intervening **eight price changes** have identical histograms and cyclic autocorrelations on these preparations. Their [third-order comparison](../pause/harmonic/README.md) recovers relative settings 0 and 2.

Even the exact eight prices leave two possible fast responses. To check this, take each branch's two next doors and the bit saying whether its leaf has a unit ready. At full funding each group supplies one or two inputs to the middle and at most one reply from the leaf. The middle can pay them all. The leaf receives at most once in the group. The [reader](read.py) checks that two groups take the 18 possible configurations per branch into a set of eight that repeat. It verifies the required balances on the actual releases. The 64 pairs give **32 distinct eight-change words, each with two continuations**. Both possibilities have the same slow response. D can distinguish the fast ones by whether F paid in the first group where the predictions differ.

Select with that single D answer on the well-funded copy. On each target copy start P at three available units plus the chosen addition. Issue through at most three doors, advance both branches according to which actually received P's payment, and add the replies and one H deposit. This predicts all **4,800** H answers at groups 29 through 88 on 80 releases. The competing continuations miss **407**. These counts include the 48 original releases and the 32 follow-ups. The identification test using D was developed on the first archive. The [next test](LATER.md) withholds D entirely.

## Replay

From here run `python3 -IBS read.py` and `python3 -IBS later.py`. The independent readers verify the digests, complete payment histories to settlement, marks and actual purchases. Run `python -IBu acquire.py` with the reference dependencies to regenerate and compare all three archives in both enumeration orders. [Native acquisition](acquire.py)
