# Can one copy carry a whole charge across a cut?

The [two-loop test](../beam/README.md) uses the second charged copy. On the first, a [second contacted listener](../echo/spectrum/README.md) supplies a later tagged return.

**Work convention.** The 1/12 below is the quadratic cost of the added field. The [three-contact action test](../tick/README.md) separates it from the work against an absolute Gauss-balanced background. Including that background gives −31/36 and −1/36 for the respective charge changes. A [timed reply](../echo/README.md) uses the first charged patch.

**Yes.** Three disjoint exchanges separate one electric unit. The signed field changes attain the exact minimum work for that separation. There is no need to wait for a wave to leave. A longer route gives the same final stocks and, on one support, the same work and clock readings while adding a wave.

[Source addresses and shot controls](../../catalogue/SOURCES.md) · [Sample](sample.json) · [Replay](read.py) · [Readings](record.json) · [Checks](test_cuts.py)

## The preparation

Use [shot 0](https://ldc.floatingpragma.ai/catalogue.html#pairs/live/77348-77458/0), release `20261203-electric-seams-v1`, run `level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The archive supplies the opening and settled charges. The [bookings](../../../../../electric.py) are simulations starting there. Park free evolution during bookings. Compare with an idle copy prepared identically. Use the recorded electric changes and zero opening magnetic displacement. Each change is in thirds of the electric unit.

| Inside set A | Exchange partners, inside ↔ outside | Change inside |
|---|---|---:|
| Both rims 77348–77458 | 1360241241 ↔ 1360241243, 1360241572 ↔ 1360241240, 1360241592 ↔ 1360241544 | +3 |
| [Rim 38077](https://ldc.floatingpragma.ai/catalogue.html#pairs/live/38077-38078/0) | 1360103510 ↔ 1360103641, 1360103517 ↔ 1360103514, 1360103519 ↔ 1360103518 | −3 |

The first uses the settled stocks directly. On the second, exchange 1360103514 and 1360103515 **outside** A on both copies first. That preparation costs 1/4. Omitting it changes the transfer to −6 and the charging work to 1/2. The reader checks the reverse bookings and every original label.

The [native check](native.py) covers every enabled gateway inside and tests the reciprocal enrollment. The third exchange on 77348–77458 uses slot 0, port 1 opposite slot 2, port 2. Its link is absent from the pair's face taps. The charged boundary needs all three links. The two preparations use different inside sets and opposite signs. Each can be read on its own.

## What is measured?

With outward divergence $D$, the three measured increments give $d=\pm D^\top 1_A$. Every closed walk has zero added circulation. Thus $C^\top d=0$ for any completion of the face chart, and the [free step](../../../../../SPEC.md#electric-seams) preserves this difference at every wait. For any shift carrying total $Q$ through these three links, Cauchy's inequality gives $\|d\|^2\ge Q^2/3$. Equality requires equal shifts on the three and zero elsewhere. Both three-exchange preparations attain it. The effective resistance between the two equipotential sets is **1/3**, with no relaxation or exterior estimate.

At launch each owner reports its signed before and after reading. Count each edge once. With $\kappa=18$ the quadratic work difference is

$$
\Delta W=(\|d\|^2+2E\cdot d)/(2\kappa).
$$

The baseline reads zero on each cut link. Thus $\Delta W=\|d\|^2/(2\kappa)=1/12$ on each support. This work uses the catalogue field reference. An unknown absolute field would require measuring its cut sum. Opposite signs on distinct supports cannot remove that uncertainty.

**Same-charge control.** Reroute one exchange over the other five edges of its hexagon. Undo the intermediate exchanges so all labels end exactly where the short route put them. This adds a six-edge circulation, orthogonal to the cut. The difference field now costs $9/36=1/4$ on both supports. On 38077 the pair sum X changes by 7. On 77348–77458 both constituent turns change by −1 so X remains unchanged. Here $E\cdot d=-3$ also leaves the work difference at **1/12**. An independent calculation of the first flux change $\Delta(AB)$ on face 77352 gives **−2** on the detour and zero on the direct route. That reading separates the two.

This establishes the graph capacitor. The [spherical test](../README.md) still needs the relation of these electrodes to two physical radii, central energy units and an echo between the same shells.

## Replay

From the research repository root with assertions enabled, the first two commands use the frozen sample. The last rereads the 32 selected rows and the earlier stock check from the mounted release.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_28.record_ball.capacitor.cuts
python -B -m "$m.read" --verify
python -B -m pytest -q model/candidate_laws/reciprocal_seam/openwave/row_28/record_ball/capacitor/cuts
python -B -m "$m.read" --verify --full
~~~
