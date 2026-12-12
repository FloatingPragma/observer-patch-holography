# One ordinary release reaches a distant charge comparison

The same exterior double at **1047** shares its negative charge with 1046 on the low source and 1045 on the high source. Either transfer has probability one half. The other half leaves the charge at 1047. No exchange is booked after release. A free marker from 913–1042 first reaches 1046 after two comparison counts and the other two stations after three. On this timing test the higher field work shifts the mean **outward by half a count**.

An independent control changes the receiving partner without changing the field work at all. A series of competing vacancies explains the shift. The double participates in one strict opening, and its two daughters then stay put. This is a measurable release and a subsequent outward signal. It supplies neither sustained acceleration nor an inverse-square strength.

[Reproduction](read.py) · [Archived ballots](ballots.json) · [Predictions](readings.json) · [Independent matching and every collar outcome](test_release.py) · [Lean identities](Release.lean)

## Two paths on the same source

Use the [916 and 924 comparison](../NOTE.md), release 20261203-electric-seams-v1, run level202-r7904, blocks 1485 and 1486, footprint 79044661257994, manifest SHA-256 c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac. Add 1553752000 to addresses. [Acquisition](ballots.py) keeps the measured links, offers and owner ballots. Prepare new sharp stocks and balanced electric readings **before** one primary pass. This is a simulated follow-up. There is no second service on an already consumed work seam.

Keep the parent placements including the neutral uppers. Add four doubles at 1054, 1052, 1047 and 1028, and the twelve compensating colours described below. Everything else is vacant. The following contacts occur in the indicated relative order by the [native priority](../../../../../../../coupled/spin_test/native.py) of their sealed ballots.

| Path | Successive owners |
|---|---|
| X | 1042 → 1054 → 1055 → 1052 → 1046 → 1047 → 1045 |
| Y | 936 → 1028 → 1072 |

At the first receiver of each path, low gives a vacancy and high gives a single colour. Compare each double to the earlier candidate, then to the later one. A double with a vacancy makes two singles. That consumes the opportunity at both ends. All other contacts of the doubles are included. In particular 1044 carries a colour and cannot take 1047. The competing 1049 contact comes after the two relevant contacts of 1054. The two paths are disjoint.

| Same initial double | Low partner | High partner |
|---|---:|---:|
| 1054 | 1042 | 1055 |
| 1052 | 1055 | 1046 |
| 1047 | 1046 | 1045 |
| 1028 | 936 | 1072 |

Each partner is a certain load-one arrival. The registered strict column has four signed amplitudes of magnitude one half. Summing both collars, the weak lower arrives with probability one half, giving an outward electric increment of +3 at the double and −3 at the receiver. Otherwise the weak upper arrives and current is zero. The separated openings allow independent outcomes. Keep both. A charge that reaches the partner has moved **one** contact. Six links of service dependence do not describe six steps of a single body.

**Neutral control.** In the low preparation use the neutral upper from 968 at 1042 instead of a vacancy. X now gives exactly the high partners. Moving the neutral upper from 664 to 936 changes only Y. Doing both reproduces every high partner while retaining the low field, charges and work. These are alternative fresh preparations. A neutral single and a vacancy have the same charge but different eligibility for a strict service. Conversely, replacing each double by a weak lower preserves its charge and removes every strict event.

## What escapes, and how far?

The six changes of the [stationary source](../NOTE.md) alone cannot radiate. A primary opportunity can transmit an altered load only through a shared endpoint and only to a lower-priority contact. The [one-step implication](Release.lean) iterates over that ordered list. The only contacts leaving the fourteen source owners go through the six outer receivers. Start there and follow every decreasing priority path. Revisiting an owner can be deleted since skipping a cycle preserves decreasing order. The complete enumeration reaches at most **28 additional owners** and depth six, without any choice of a remote closure. X attains depth six. This bound covers primary decisions on common initial exterior stocks. It does not restrict subsequent freely propagating field records or journal copies.

Compare the high-minus-low **mean** electric reading on each of three untouched seams, signed at the first end. Count zero is the completed primary pass. From that appointment compare the same continuing c3 field steps on the c6 record clocks.

| Exterior seam | First nonzero count | Difference |
|---|---:|---:|
| 993–995 | 1 | $-2/15$ |
| 664–667 | 2 | $-2/135$ |
| 736–784 | 3 | $1/162$ |

The [free step](../../../../../../../SPEC.md#electric-seams) takes a mean write of $3/2$ towards each selected partner. Subtract the low writes from the high ones and propagate the result. The static gradient cancels on these taps. The two neutral blockers reproduce the entire outgoing difference. All three outputs agree with the idle arm when the doubles are replaced by lowers. Every starting seam touches two measured faces. Each receiving seam touches two of the inner 61 faces. For three steps any intervening face in the transfer polynomial neighbours a receiving face and belongs to the measured ring. No unobserved return enters these predictions.

**Timing calibration.** Use the lower substitutions on separate copies. One booked full swap supplies a marker, with its signed current divided out. From 913–1042 take the largest absolute electric response among the enrolled contacts of each receiver. It vanishes everywhere at counts zero and one. At count two 1046 reads $1/810$ while the other two read zero. At three both remaining stations read $11/7290$. An absolute error below $1/1620$ distinguishes the calibrated first arrivals with a separating threshold. The 913–924 marker confirms the three readings. A marker at 916–948 reaches all three together at count two. Thus the first timing comparison depends on the named emitter. Service priority supplies no elapsed time and the three readings do not define a common proper radius.

## Paying for the probe

In setting A add colours at 1043, 1053, 1050, 1073, 1001, 1003, 1044, 1078, 1079, 939, 1075 and 1074. In setting B replace 1079 and 1074 by 1041 and 938. These compensators include a supplied single at 1044. The declared integer field routes in [setup](read.py) send one unit from each double towards its earlier candidate and two towards its later one in A. Reverse the amounts in B. Continue the assigned units to the colours. The replay checks outward sums at every owner. The added currents avoid the six switched contacts. With zero initial magnetic displacement both settings give quadratic field prices $67/36$ and $73/36$ for the low and high arms.

For each transfer the electric shift is +3 against an initial −1 or −2. The field work is $+1/12$ or $-1/12$. Swapping the setting interchanges those prices. Equal weights cancel the change for each fixed four-bit transfer result. Thus the $1/6$ difference in **mean quadratic field price** survives the primary pass and free propagation. Individual settings have nonzero transfer payments. No cancellation of the additive oscillatory price, material energy, calibration or support work is assumed.

Run in RER. Omit the Collider option for the saved input.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_26.catalogue_source.transfer.support.static.release
d=$(printf %s "$m" | tr . /)
PYTHONPATH="../large-defect-collider:$PWD" python3 -B -W error -m "$m.read" --collider ../large-defect-collider --verify
python3 -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true "$d"
(cd Lean && lake env lean -j2 -DwarningAsError=true "../$d/Release.lean")
~~~
