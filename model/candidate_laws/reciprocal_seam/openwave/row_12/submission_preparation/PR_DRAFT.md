# M10 · Row 12 · A two-thirds electric winding on a prepared colour pair

**Archived research draft · HOLD.** The [checklist](CHECKLIST.md) records the partial assessment and the [current scientific audit](../FULL_CREDIT_AUDIT.md) records the remaining test.

On the Level 202 Reciprocal Seam simulator, observers enclosing a delivered antisymmetric colour pair recorded three outward electric fluxes of **zero, zero and $+2e/3$**. Reading the same gateway from the other side reversed its sign. A separate material detector on fresh copies of that delivery measured **$Q/e=+0.67715\pm0.02075$** at simultaneous 99% coverage. It also resolved the matching colour-centre phase and Casimir $4/3$. [Observer records](data/electric-endpoint.json) · [Illustrated Atlas page](atlas.html)

### Requested review

Please review the scoped result for **partial credit (⚠️)** if Reciprocal Seam is adopted for M10 and the result is reproduced in-platform. Row 12 asks whether fractional electric charge arises as partial winding on a quark string. This construction realizes the spatial winding of a localized, prepared quark-like colour endpoint. The preparers selected the antisymmetric pair and booked its separation. The model's selection of that configuration from a preparation fixed independently of the row remains open. At the reviewed OpenWave revision the M10 pin is Interval Echo and its Quarks cell is 🚧. The proposed Reciprocal Seam pin is `161baf823dbdb809627b254cf5c2020964460dc2`. [OpenWave criterion, regime and award rules](https://github.com/openwave-labs/openwave/blob/f08908e375eae6a8cf11414a4c535c69c62a7cd1/MODELS.md#summary-status) · [M10 cell](https://github.com/openwave-labs/openwave/blob/f08908e375eae6a8cf11414a4c535c69c62a7cd1/MODELS.md#oph-m10) · [Proposed law](https://github.com/FloatingPragma/observer-patch-holography/blob/161baf823dbdb809627b254cf5c2020964460dc2/model/candidate_laws/reciprocal_seam/SPEC.md#electric-seams)

**Dependency on the separate re-pin PR.** That PR proposes moving M10 from Interval Echo at `09f062f77f7f540f2783f128ae6314c5d8b818ea` to the electric-seam revision above. This row uses that exact revision. We reproduced the delivery and all detector records using the pinned law and the packaged assay. The balanced starting reference, occupied ports and booked exchanges are experimental settings. The official row decision follows adoption of the nominated revision. [Separate re-pin proposal](../../../../../../openwave/PR_Repin_Reciprocal_Seam/PR.md) · [Native reproduction](METHOD_NOTE.md#reproduction)

### What the observers can infer

1. A neighbouring owner starts with an electrically neutral reference. Each seam of the destination boundary reads zero. Two exchanges carry the two colour stocks, one after the other, through the same gateway to distinct interior ports. Each exchange writes the transferred charge into that very seam. The destination boundary consequently reads $0$, then $+e/3$, then $+2e/3$. Both orderings of the colours write identical fields and retain the relative minus sign of the pair. [Native exchange and delivery](source/electric_endpoint.py)
2. Walk once around the destination. Each outward reading $E$ advances the reconstructed dual electric angle by $E/e$ turns. Interior seams cancel in pairs. On the calibrated preparation every enclosed charge change equals the change in outward flux, and circulating the field around a face contributes zero to that charge balance. The signed perimeter advance is therefore exactly $Q/e$. For this pair it is $+2/3$ turn, with phase $e^{4\pi i/3}$. The same implication holds after deforming the boundary across neutral patches. [Native conservation theorem](https://github.com/FloatingPragma/observer-patch-holography/blob/161baf823dbdb809627b254cf5c2020964460dc2/model/candidate_laws/reciprocal_seam/openwave/row_01/seam_field/SeamField.lean#L8) · [Enclosing-turn and phase-map theorems](source/StringEndpoint.lean)
3. With only two owners of nonzero charge modulo $e$, some path of nonzero seam phases must connect them. Otherwise the component reachable from the first owner would have a zero boundary reading and a nonzero enclosed phase. Here the pointers locate the connecting gateway directly. Two different physical perimeters give the same positive turn. The compensating owner gives the negative turn and both owners enclosed together give zero. [Endpoint connection proof](source/StringEndpoint.lean) · [Ordered perimeters and pointer readings](data/electric-endpoint.json)

| Perimeter on the delivered preparation | Signed electric turn |
| --- | ---: |
| Pair's owner | +2/3 |
| Pair's owner plus a neutral neighbour | +2/3 |
| Compensating owner | −2/3 |
| Both owners together | 0 |
| Separate bypass owner | 0 |

The independently commanded colour-centre comparison gave quadratures $(-0.49960,-0.86652)$, with simultaneous 99% radius $0.00906$ per component. The electric perimeter predicts $(-1/2,-\sqrt3/2)$. A symmetric pair generated the same electric seam records and centre phase within uncertainty. The odd-exchange reader distinguished them, with 262,144 of 262,144 odd clicks for the antisymmetric pair and zero for the symmetric pair. Disconnecting the flux update while delivering identical material left every destination boundary reading zero. These are simulated detector draws and exact finite seam comparisons. The earlier $+0.66453\pm0.02075$ charge result used a separately prepared held pair at the same address. [Counts, distinct preparations and controls](data/electric-endpoint.json) · [Detector calibration and geometry](data/calibration-and-chart.json)

### Proposed cell text

> ⚠️ On a prepared antisymmetric colour pair, native exchanges write a localized electric connection. Two enclosing perimeters read +2/3 of a turn, the partner reads −2/3, and a joint enclosure reads zero. The delivered charge meter gives +0.67715 ± 0.02075 in units of e. The pair and separation bookings are supplied. Selection of a localized quark string by the model remains open.

### Reproduction and review

From this packet directory, run the commands below. The checker uses Python's standard library and the two included JSON files. It reconstructs the transported fluxes and the signed detector estimates independently of the candidate code. The self-test challenges that reconstruction with eight altered records. [Independent checker](headline.py) · [Full method and native replay](METHOD_NOTE.md) · [Task and prior knowledge](TASK.md)

```sh
LC_ALL=C shasum -a 256 -c SHA256SUMS
python3 -I -S -B headline.py
python3 -I -S -B headline.py --self-test
```

**Local filing status · HOLD.** This is a retrospective, human-review packet. The proposed column patch registers a reproduction task and carries its evidence. A cell decision depends on the pin review, the platform's reproduction and the maintainers' judgment. The local scientific assessment is Partial. [Choice and filing audit](CHECKLIST.md) · [Proposed column diff](upstream.patch)
