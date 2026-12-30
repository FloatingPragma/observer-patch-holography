# Two outlet readings predict the response of a stopped optical transfer

Two observers compare what they received after **eleven admissions each** on the same stopped flight. Observer 33360898 cannot distinguish the preparations from its complete book. Observer 33363999 receives one extra payment under the second preparation. Both record identical answers to all 384 follow-up questions.

That difference specifies a test for OW-01. Suppose independent measurements identify the carried response at P and Y as one sharp value q, both far references as +1, and near references N and T as 0 and +1. If that quantity adds and is conserved through the working turns, **only two more outlet readings are sufficient**. Call them L (33363982) and B (33363999). The predicted account is

    3 L + B = 6 − 5 q.

Thus q = +1 predicts a weighted reading of **1**; q = +½ predicts **3½**. The native instrument below measures work. Using this prediction to identify an electric charge requires independent electric qualification of the stated source, outlet and conservation premises.

## The held comparison

Mount the Level 202 optical flight used in the [two-face experiment](../README.md), stop it at its eighth payment to P, and leave one reserve at each of ten workers. The first preparation redeems the optical arrival at P, adds seven P jobs and three at the far mate. The second parks the optical arrival, adds three at Y and eight at F. Each arm admits eleven units. The second uses one more fresh grant in place of the parked arrival. Each question uses one grant at F and three at each of the two pilot payers. Both observers date their books from their own paid pilot receipts. There are 386 questions before intake, an intake closing ticket and 384 follow-up questions. Each loading was acquired on two cuts, positive orientation at width 5 and negative at width 6.

The finite calculation covers all 59,049 possible initial working-door settings of those ten workers with their residents, including all 11,880 recurrent settings. Both loadings finish at the same working doors, with the same reserves. The signed differences in the table are first preparation less second. The bilateral records confirm each difference independently on the emitting worker's outgoing payments and the corresponding outlet's incoming receipts.

| Outlet | N, 33358336 | T, 33363973 | L, 33363982 | B, 33363999 | Each of the other four |
|---|---:|---:|---:|---:|---:|
| Extra payments | +3 | +1 | −3 | −1 | 0 |

A direct proof uses the three neighbours paid during each full ordinary turn. Use p, y, f and m for the portable readings at P, Y, F and the far mate. Use n and t at N and T. Suppose the quantity adds per copy, the near and far readings transport as stated, and the retained contribution of a worker after payment depends only on its working door and reserve. Each worker then returns to its opening contribution in a full cycle of three payments. At the near end the consecutive interior readings are 3p−y−n and 8p−3y−3n−t. From the far end they are 3f−m−L and 8f−3m−3L−B. The two calculations reach the same worker, giving

    8p − 3y = 8f − 3m + 3n + t − 3L − B.

The equality of the working doors alone would not exclude additional history-dependent storage of an electric quantity. This is a physical premise for applying this proof to electricity. With p=y=q, errors bounded by ±ε on independent readings propagate as

    |q − q̂| ≤ (8 ε_f + 3 ε_m + 3 ε_n + ε_t + 3 ε_L + ε_B)/5.

If the two far standards are established to be one common f, replace their two contributions by 5 ε_f. With f=m=t=1 and n=0 exactly, only (3 ε_L + ε_B)/5 remains. This bound applies to any conserved additive quantity satisfying the premises.

## What the work instruments read

Each receiver values an incoming payment at its own outlet at 495 work units and all other outlets at zero. It also measures the change between its beginning and ending clock words. Ten loadings per cut yielded twenty native records.

| Intake | Work at 33360898 | Work at 33363999 |
|---|---:|---:|
| Park the arrival | 0 | 0 |
| Redeem the arrival at P | 41 | 19 |
| Park the arrival, admit one at Y | 91 | 14 |
| Park the arrival, admit one at F | 14 | 91 |
| Park the arrival, admit one at the far mate | 19 | 41 |
| Eight P and three far mates | 385 | 275 |
| Three Y and eight F | 385 | 770 |
| Three P and three F | 165 | 330 |
| Five P | 205 | 95 |
| Six Y and eleven F | 700 | 1085 |

On the first receiver’s work scale the general four-turn equation reads 55 on both sides; on the second it reads 110 on both sides. Assuming p=y for either work scale would fail its measured single-source calibrations. The held preparations have identical follow-up words at both receivers. The second receiver’s one extra payment at intake accounts for exactly 495 work units.

Two controls separate the readings an observer can compare. Three P and three F restore the thirty-position counter to blank, but both observers record different follow-up words. Five P versus six Y plus eleven F match the full follow-up words from every recurrent setting, while the two complete native books differ by one and two intake payments. These two preparations use different numbers of admissions. Across all 59,049 possible openings, this second control always gives the same eight outlet differences. The workers finish at the same working doors on 40,831 openings; the other 18,218 retain a different setting. This distinction disappears on the recurrent openings used for the detector.

## What remains open on charge

Even if independent standards already give T,Z,C,N the readings +1,+1,0,0 and give both far sources +1, all recorded work tickets still admit either q=1 or q=½. Two explicit conserved accounts on the sixteen distinct workers of the eight- and ten-worker instruments exhibit this. In each account a worker has three times its assigned value equal to the sum over its neighbours. Its working door retains the difference between the payer and recipient readings, which sums to zero after one turn. The two accounts predict different outlet values. They preserve every observed work receipt and illustrate the remaining freedom in electrical identification.

The gauge paper’s five-level matter code and the Lean theorem `quotient_spectrum` imply integer charge for a zero-colour-triality product once the physical quotient and electron normalization apply to it. The Lean `half_singlet_phase` and `kernel_with_half_singlet` controls show why a combined exposure of two conjugate products can conceal a single-product phase. The two-outlet calibration addresses one stopped transfer. The universal charge claim would also require a proof covering the independently isolatable product domain. [Gauge paper](https://github.com/FloatingPragma/observer-patch-holography/blob/main/paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex) · [Finite charge theorem](https://github.com/FloatingPragma/observer-patch-holography/blob/main/model/candidate_laws/level_indexed_repair/openwave/ChargeSpectrum.lean)

## Reproduce

From this directory under `centre/electric_comparison/` run

```sh
python3 -IBS check.py
python3 -IB acquire.py
```

The first command checks both all-setting identities, the twenty complete bilateral records, and the single-receiver work prices. The second mounts both cuts again and compares the complete uncompressed archive byte-for-byte. Acquisition uses the numerical and native engine dependencies of the parent experiment.
