# Can a paid drive beside an occupied catcher distinguish its product?

**Reversing the drive changes what the first relay measures. A fresh grant at the same catcher reproduces the complete response in every one of 240 trials per collar.** At opening 512 a different experiment does distinguish how the source grants were admitted. It requires two simultaneous probes and a quiet drive. It reads which relay paid first.

## What the observers measure · 2a and 2b

Start with the 20 identified source openings at which both products reached 33363974 and 33360903. On the original priority, the earlier work equipment assigns these two catchers +1 and −1 respectively. Repeat both priorities with all marks disabled. On each copy, mount the drive on the first two guide relays of **one** catcher. Remove their two guide residents and aim the relays' doors at each other before production. During production they remain silent. At every active site, every unmarked signed payment and receipt of the genuine source agrees with the original stopped record. Both catchers have received their unit and neither has issued a payment. [Source selection](../THIRD.md) · [Independent work readings](../JOIN.md)

Call the first relay Y, the next Z, and the catcher C. Give two grants to Y to buy a single Y→Z payment, two to Z to buy Z→Y, or one to each for a quiet control. All three preparations leave one grant at each relay. C still has its original unit and has made no payment. Give one grant at C and allow ordinary clearance. Y compares its ordered tickets after the drive, on its own local record. Here + means paid and − means received. R is Y's other neighbour.

| Local setting | All subsequent tickets at Y | 33363971 measures alongside catcher 33363974 | 33360898 measures alongside catcher 33360903 |
|---|---|---|---|
| Z paid Y | −C, +Z | First payout to 33360900 | First payout to 32674309 |
| Y paid Z | −C, +R, −R, +C | First payout to 33363992 | First payout to 33360921 |
| Quiet | −C, +Z, −Z, +R, −R, +C | First payout to 33360900 | First payout to 32674309 |

The drive precedes redemption. At the catcher contact itself the outward paid leg would already be an issue at the catcher. Using the first relay permits a completed drive of either sign while both products are still caught. Features later in the paths also distinguish the two guide assemblies. They have different wiring and the stocked substitutes reproduce them.

For every setting, the complete release records at **all active stations** are identical under three substitutions. Two controls admit the original pair of source grants in either order with full clearance between admissions. Both catchers still record their actual receipt from the same inlet, 33363969 or 33360896. Neither ring witness sees the simultaneous meeting. Only one surplus is mobile after an individual admission to a settled bank. The third control suppresses production and deposits one fresh grant directly at each catcher, with the same apparatus and release grant. A fourth control leaves both catchers empty. The same release grant then yields zero tickets. The 20 openings, two catcher choices, two receipt priorities and three drive settings give 240 genuine continuations for each of the two collar widths. The widths repeat the same trials. [Native acquisition](acquire.py) · [Cold reader](read.py) · [Signed tickets](tickets.json.gz)

## What a simultaneous probe can distinguish

On separate copies after the drive, leave the catcher untouched and give a simultaneous grant to each of the two drive relays. At opening 512, source axis 0, 33363971 first **receives** from 33360900, then **pays** it on the quiet joint-source trial. It first **pays** and then **receives** when the left source settles before the right is admitted. In the other assembly, 33360898 first pays and then receives from 32674309 after the joint source. At the left-first setting that order reverses. The matched original source on this opening was independently distinguished by ring witness 32674305. Right-first admission reproduces the joint-source probe results. Every other tested opening reproduces them in both orders. Both tested receipt priorities and both collars give these results. The distinction is between two admission histories on one opening. Its sign changes with which relay is watching.

The simulator alternates two sets of eligible payers. The two histories leave opposite sets due first on this exceptional quiet cut. A race with both facing stations now funded turns that ordering into an actual local payment or receipt. This is an explanation of a reading on a relay's own book. The service order supplies no elapsed physical time.

## Finite implication for further electric probes

For the genuine and the two successive-admission preparations, native acquisition compares every site's stock, next door, payments per door, absolute credits and absolute debits at the stopped cut. All match for each of the 20 source settings and both priorities even though the source books differ. Once a nonzero drive makes its single actual transfer and clears, the next eligible set also matches. Its identity is fixed by the payer of that transfer and the two ensuing empty visits.

For these mark-free cases, the service code selects a payer's transfers from its stock, door and the eligible set. The fixed neighbour and priority tables determine the receiving tickets and their order. Equal values at the driven cut therefore give equal new signed tickets, stocks, hands and local counts at the next service. Induction extends the equality through any identical subsequent external grants and native service choices, including multiple simultaneously eligible payers, within the implementation's admissible domain. Feedback chosen from the common new signed receipts gives the same continuation. Old source notebooks, history-dependent controllers consulting them, inked pages and observations on a different preparation are outside this implication. For the fresh local substitution the equality tested here covers only the recorded single-release comparison. The original ring's doors may differ. [Native service](https://github.com/FloatingPragma/observer-patch-holography/blob/cb090cbd6f1ae7eda703bd5413533f9789e2b84d/model/candidate_laws/level_indexed_repair/service.c#L76-L149)

Two probes check the powered implication on the same cuts. Simultaneously fund the two source mouths again, or simultaneously fund the two local relay mouths. In 320 joint-versus-successive comparisons per collar for each probe, all signed tickets agree. Even on the quiet cut, a single extra grant on a settled bank enables at most one payer at a time. Once permitted to clear, it follows the same doors from equal stocks and hands irrespective of which service set was due first. A quiet simultaneous challenge is where that simpler single-grant argument can fail, as the measured example shows.

For OW-01 and OW-08 this excludes an electric-sign determination by this driven release and its unmarked continuations against the successive-source substitutes. The paid drive gives a resolved change of exit; fresh stock reproduces that change. An independent electric comparison could act before source clearance or couple to another demonstrably retained reading.

## Reproduction

Run `python3 -IBS read.py` for the cold check. In the reference simulator's NumPy environment, run `python3 -IB acquire.py --width 8`, then replace 8 with 10. Each independently regenerated acquisition must equal the uncompressed archived JSON byte for byte. Archive SHA-256 is `21373c2092b5ae0db21c48449548507c131bac7f643203fac9c4bae7d686c92c`.
