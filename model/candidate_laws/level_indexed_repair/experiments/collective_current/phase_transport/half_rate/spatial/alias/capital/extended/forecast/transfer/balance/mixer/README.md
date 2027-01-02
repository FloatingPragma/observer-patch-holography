# One observer can read the relation between two rhythms

[A detector with no individual sign](comparison/README.md) reads the relation on eight starts of a quiet Level 202 sphere. On starts 9–13 it loses the distinction while both original readers still have their signs.

**2a · OW-03, OW-30.** D records whether one neighbour paid in two successive groups. After two grants this tells D whether the outer signs agree, even when every individual free payment book has the same distribution and two work totals stay fixed. The revised forecast got all ten payer groups on **448 of 448 delayed trials**. The original forecast failed on half the simultaneous trials.

[First forecast](PLAN.md) · [Revised forecast](DELAY_PLAN.md) · [Payment routes](route/README.md) · [Earlier information](past/README.md) · [One-grant comparisons](../alternatives/README.md)

[Intervening receipt and local triggers](between/README.md) · [Sender clock](witness/README.md) · [Three work tests](output/README.md) · [Free transfer to T](free_wave/README.md) · [A common wave and price fit](../../../../../../priced/README.md)

## The comparison at equal work

Use the [three rings](../../../../../../FIT.md). A first launch (f) and an opposite launch (o) give the same repeating four signs shifted by two marks. With the middle ring launched twice (b), take either **fbf and obo** or **fbo and obf**, equally often. The outside signs agree in the first pair and differ in the second. The laboratory supplies these equal weights.

1. Each outside sign has probability 1/2 in either pair. More strongly, at each of 52 stations taken separately the two free books have the same distribution through clearance. This includes its own launch tickets, starting balance and door, signed entries and cut position. At P1 even [adding the histories carried by earlier internal payments](past/README.md) cannot distinguish the mixtures locally. With that extra exchange D could already tell at P2. Comparing sites can also reveal more.
2. Every preparation costs **67 and 8** grants on the two [purchases](../ten/README.md) across P1 and P2. With the middle blank, the costs are **67 and 10**. These are totals on separate copies. Individual bids and joint transcripts need not agree.
3. On a new copy after P1, give one grant at each of two sites. No one uses launch labels to choose the grants. D reads its own entries. Group receipts separated by outgoing payments. Close a group on the next issue. Write one if the named neighbour paid, zero otherwise.

| Mounting | Observer receiving the primary | Primary payer | Left and right grants | D | Named neighbour |
|---|---:|---:|---|---:|---:|
| Bounded Level 202 | 65180 | 65157 | 65278 and 64768 | 65252 | 65255 |
| Complete Level 5 | 2034 | 2045 | 1646 and 2028 | 1616 | 1623 |

With the middle doubled, groups five and six give **10** for both matching launches and **01** for both differing launches. Removing the right grant hides the right choice from D throughout the recorded intervention. With the right grant alone the two mixtures have overlapping answers. The [matched changes](route/README.md) identify an ordinary payment path.

## The forecast that failed

The pilot searched fixed grants on the first bounded scan at P1 with a single middle launch. It gave 01 for matching and 10 for differing signs. We [froze that rule](PLAN.md). It passed on both single middle choices and reversed on the double. On the blank, even the one-payment total failed on 20 trials.

| Start | Middle f or o | Middle b | Middle blank |
|---|---:|---:|---:|
| Each P1–P6 on bounded Level 202 | 16/16 | 0/8 | 0/8 |
| Each P1–P4 on complete Level 5 | 16/16 | 0/8 | 0/8 |
| All starts | 160/160 | 0/80 | 0/80 |

The eight pilot settings passed. The reserved trials gave **152/312**. With neither grant, left alone, right alone and both, the unchanged forecast gives 88, 0, 126 and 160 exact matches out of 320 respectively. These counts include repeat scans.

## Change the timing after release

Keep the left grant at the cut. Wait for one or two further primary payments to the central observer before giving the right grant. Our [second forecast](DELAY_PLAN.md) took the first ten payer sets from the following rule. Let $l,r$ be the outer companion bits at release, $a$ the number of middle launches and $d$ the delay in primary payments. Complement $r$ for odd delays to get $r_d$.

* Start with 65277 alone if $l=1$.
* Take $5-a+d-r_d$ triples.
* Alternate 65163 alone with the pair 65277 and 65255.

The rise of the first split by one group reverses the answer. At groups **nine and ten**, a single middle launch gives 01 for agreement. A double or blank gives 10 for agreement. A mismatch reverses either pair. D receives once from each neighbour and then, counting the issues following each of the two groups together, pays once through each door. The chosen payer contributes exactly once. The *order* distinguishes the two preparations.

| All ten groups correct | One primary later | Two later |
|---|---:|---:|
| Bounded 202 | 160/160 | 128/128 |
| Complete 5 | 96/96 | 64/64 |

The 320 simultaneous records were used to develop the rule. Extending it beyond ten on those records fails at groups 12–16 on all 32 fourth starts on Level 5. The two scans are checks of the same preparations. No rates follow from the acquisition horizon.

## What moved on D's clock?

In each of 384 pairs, hold everything fixed except the right launch. Number the first nine payments from the named neighbour after the cut. On D's **entry count** just one moves, number $5-a+d$. It moves by two entries on bounded Level 202 and one on Level 5. Its position among receipts moves by one and zero respectively. From that payment onward, the **intake count** differs by one even after entry numbers agree again. A triple can split into two groups carrying the same three payments. That distinction is visible on D's own record. It gives no evidence for a lasting change of frequency.

## Which physical claim follows?

The intervention reads a relative sign while the individual unprobed distributions and the two work totals stay fixed within a middle setting. It can do so by ordinary communication. D already made a launch payment to the named neighbour exactly for an opposite left launch. Together with the measured sign relation, D can recover **both** outer signs in one trial.

In particular a single qubit cannot encode the complete comparison at fixed middle, cut and delay. The four preparations give four distinct certain joint reports to one fixed instrument. Their supports must be mutually orthogonal, requiring at least four dimensions if no information is passed outside the model. Two classical bits suffice for these reports. This argument includes the launch memory. It does not constrain a smaller subsystem with that memory kept separately. Neither incompatible quantum measurements nor the [free quarter-period sign](../../../../../../QUARTER.md) follow. The work totals do not yet determine a rest energy or a wave number.

Run `python3 -IBS read.py` for the [simultaneous](pages.json.gz) and [delayed](delayed.json.gz) comparisons, `python3 -IBS ordinal.py` for D's clocks and the separate checkers in `route/` and `past/`. With the native dependencies, `python3 -IB acquire.py` and `python3 -IB acquire.py --delayed` repeat the two acquisitions and compare all decompressed bytes.
