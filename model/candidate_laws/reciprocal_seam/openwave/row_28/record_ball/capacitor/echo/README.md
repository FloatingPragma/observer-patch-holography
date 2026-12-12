# Can the other plate send a reply?

The [second relay](spectrum/README.md) replies after four free comparisons to the same launch. A further listener sees a predictable change in waveform. [Restoring each charge](direction/pilot/README.md) with a silent preparation leaves one independent exterior signal here.

The [second exterior contact](direction/README.md) distinguishes two electric responses. One mixed launch leaves every exterior field reading unchanged.

The [phase reference](reference/README.md) tests both contact gains against a repeatable background. The [clock and bearing test](../local/README.md) spells out what this echo leaves undetermined.

**Yes, in the field comparison.** At 1360241572 the outgoing challenge and a reply are separated by two free readings with a sharp relay. A coherent relay that takes one reading to respond gives a return at three. The second test never inspects an intermediate field or asks a controller to recognize the challenge. Both tests use one free comparison each way.

[Charged preparation](../cuts/README.md) · [Address audit](../../catalogue/SOURCES.md) · [Extra rows](helper.json) · [Reader](read.py) · [Receipt](record.json) · [Independent controls](test_echo.py)

## Who sends what?

Start with [77348–77458, shot 0](https://ldc.floatingpragma.ai/catalogue.html#pairs/live/77348-77458/0), release `20261203-electric-seams-v1`, run `level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Use the three exchanges of the first [cut](../cuts/record.json). Its two electrodes include the owners 1360241572 and 1360241240. The table gives owner / slot / port. The openings, addresses and sharp charges come from the archive. The experiments below are simulations.

| Booking | First endpoint | Partner | Change in thirds if exchanged |
|---|---|---|---:|
| Prime outside | 1360241243/1/8 | 1360241242/1/10 | +1 |
| Challenge S inside | 1360241572/1/2 | 1360241575/2/1 | −4 |
| Reply R outside | 1360241240/1/3 | 1360241243/2/0 | +1 |

Prime on every copy before timing. The helper has just one mutually enrolled link. Its write is another exact gradient. It costs 1/36 on the opening reference, separately from the charging work 1/12, and excites no face. Without priming, the two outer stocks have equal charge and exchanging them sends zero current. All the bookings use the [charged exchange](../../../../../electric.py). The two earlier capacitor routes already touch the outside plate. A route choice there could be read at count zero. Instead the challenge is the full S exchange or idle, entirely inside.

Count from the end of launch on the continuing record of **1360241572**. Under [c2, c3 and c6](../../../../../SPEC.md#declared-construction), each participating reader makes one free comparison per count and the appointments match. Park the field for bookings. The response of R to a unit S pulse is zero at launch. At one comparison it is

$$
-h^2(C A^{-1} C^\top)_{RS}=1/9.
$$

The only common face is 77352 with opposite orientations and weight one. Reciprocity gives the same response on return. The common gradients persist. The signed readings below include the other opening fields. The [complete chart window](../../../../../particles/observer_census/free_field/rest_term/extract.py) covers every face incident to S, R and the neighbours of the S faces. The first R and second S readings therefore require no assumed boundary value. The later **differences** use only the known return pulse.

## Sharp local comparison

In the exact field replay, supply a local controller at 1360241240. After one comparison it exchanges R if its signed reading is below 22/171. The electronic decision and turnaround consume no additional free comparison by hypothesis.

| Test | R at count 1 | S at count 1 | S at count 2 |
|---|---:|---:|---:|
| Blank | 20/57 | 7/3 | 778/513 |
| Challenge, blocked reply | −16/171 | −7/9 | −782/1539 |
| Challenge, live reply | −16/171 | −7/9 | −611/1539 |

The forward decision survives errors strictly below 2/9. The return survives errors below 1/18 with a midpoint decision. Delaying the response one free step delays its first effect one step. This sharp trigger assumes readable classical values. A single quantum sample need not give its mean.

## Coherent reply with one comparison of dwell

Use the [two charged splitters](../../../../row_02/dressed_charge/ECHO.md) and [one-step work phase](../../../../row_14/transfer_clock/README.md). At count 1 apply $(I-iR)/\sqrt2$ with R the full exchange including its current. Wait one comparison and apply its adjoint at 2. Keep both material outcomes. In the control leave a distinguishing copy of the intermediate stock order. There is no feed-forward from the source. These coherent bookings and the path recorder are supplied apparatus. Use c4 with the full quadratic seam phase, compensated extra phases, fixed longitudinal readings and a displaced c5 vacuum.

If the mean on R at count 1 is $u$, the probability of the exchanged order at count 2 is

$$
p(u)=[1-V\cos((1+2u)/108)]/2,\qquad V=\exp(-\mathrm{Var}(E_R)/5832).
$$

Indeed the early and late alternatives differ by the phase of raising the electric reading by one during the wait. The magnetic factor commutes with the shift. The initial full challenge changes the mean and leaves the variance fixed. A path copy gives 1/2. A splitter at launch and its inverse at 1 would compare the opening R reading, identical for both challenges.

The first split gives the same mean current 1/2 in both arms of the comparison. Off-diagonal terms vanish from field means while the two labels differ. At recombination only the mean electric field on R can change. Its increment is the change in probability of the exchanged order by local charge conservation. All other electric readings and magnetic fluxes commute with the exchange. Thus the live minus copied source mean stays zero through count 2, then equals $(p(u)-1/2)/9$ at 3. Subtract the blank from that difference. The result is **−0.0000053230283 V**. This isolates the part of the reply that depends on the message. It excludes an unconditional return pulse. These first counts concern this instrument.

The [ground variance bound](../../../../row_26/catalogue_source/broadcast/NOTE.md) gives variance below 32. The reader bounds the magnitude between 0.00000529 and 0.00000533 using the sine product and rational Taylor bounds. For a conservative resolution forecast the final source variance is below 40. Indeed a one-step return coefficient is 1/9 and the two-step matrix $I-3J+J^2$ has norm at most one for $J=h^2 C A^{-1}C^\top$ with spectrum in $[0,1]$. The two extra currents are the first exchanged-order projector and the difference of final and first projectors. By the triangle inequality the standard deviation is at most $\sqrt{32}+(1+2/9)/2$. With $2^{52}$ independent trials per arm, Chebyshev bounds the chance of error above 0.0000025 in the four-mean difference by 0.00569. No such trials were taken.

## Does the echo determine curvature?

The [field clock](../../catalogue/README.md) gives 1/3 per free comparison. Subtracting the known relay dwell leaves half a round trip of **1/3 in field units**. Booking and processing times in proper units have no calibration here. If this half duration and the charging work 1/12 are conjugate local units at the emitter, a common stationary lapse cancels in $WT=1/36$. Identifying them with a radial light time and spherical Maxwell work is an additional hypothesis.

For the [proposed radii](../README.md) $a^2=1/6,b^2=7/36$, round vacuum would require $\gamma=WT/(HL)=3.8302228362$. With the illustrative $\gamma=1/(2\cdot137.036)$ the product is **1049.76 times** the round prediction. The second radius comes from a different support. No measurement assigns it to this outer electrode.

Even granting these radius and lapse labels, a regular nonround comparison fits. Keep $q^2=1-x^2$ and set $g=q/U=1+\tau x^2$. Both null signs hold as in the [control](../README.md). Relative to the round product the factor is $(1+\tau ab)[1+\tau(1-(b-a)/L)]$. The positive solution is $\tau=174.213806827$ for that illustrative calibration. A common radius scale can then match the duration and hence the work. The records establish a two-way response on the enrolled chart. They leave the physical shell, clock and coupling identifications open.

From the research repository root run the first two checks offline. The third rereads the mounted samples, including two additional 83-byte rows.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_28.record_ball.capacitor.echo
python -B -m "$m.read" --verify
python -B -m pytest -q model/candidate_laws/reciprocal_seam/openwave/row_28/record_ball/capacitor/echo
python -B -m "$m.read" --verify --full
~~~
