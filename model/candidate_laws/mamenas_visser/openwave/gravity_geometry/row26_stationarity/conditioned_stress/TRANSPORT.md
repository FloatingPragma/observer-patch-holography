# Two material receivers collect conserved work from the conditioned cell

Two simulated observers sampled the same conditioned twelve-tag cell and attached a cold store to each end of one of its six disjoint same-plane pairs. They recorded the incident donor level, comparison sign, final donor level and final store level at each contact. On every allowed event, the donor lost exactly the number of rungs its own store gained. At source setting −1/32 the two laboratories measured **0.60839 and 0.60834** units of total work delivered per sampled pair. Repeating the sign measurement on separate specimens while leaving the donors on ordinary product service delivered zero. Cold donors also delivered zero.

The overlap source changed **which work deliveries occurred together**. The predicted change came from the conditioned word frequencies and the independent clock scales of the two material sectors. Neither the area nor an astronomical quantity entered this prediction.

| Held −1/32 change relative to ordinary | Station A | Station B |
| --- | --- | --- |
| Sum of the two collected energies | [−0.00003651, +0.00003668] | [−0.00003671, +0.00003665] |
| Product of the two collected energies | [−0.00012455, −0.00006788] | [−0.00012455, −0.00006785] |
| Product change predicted from the word and clock standards | [−0.00009726, −0.00009534] | [−0.00009727, −0.00009532] |

The sum is in chart energy units and the product is in squared chart energy units. Each energy unit is ℏ divided by the supplied clock’s reference exposure. Reversing the source strength reversed the product change at both stations. Replacing the source’s physical sign with a fair coin preserved the ordinary product within uncertainty at both strengths. The original source’s fixed-volume −1/32 modular contrast independently lay in [+0.000879552, +0.000880069] nats. [Calibrated source experiment](README.md) · [All transport comparisons](transport_results.json) · [Joint material/store/sign records](transport_counts.json.gz)

## What travels and how it is normalized

Use the source’s actual original-start, veto and retained-word cohorts. For each repeated retained word, enroll the declared polarized angular material at the two chosen endpoints, record the incident level, and bring each into retained comparison with a separate cold receiver of the same sector. Both endpoints of a same-plane pair use the same native rotation frame. Each cold store is matched to its own donor, including when the two donors occupy different sectors. This sharp level read is an explicit diagnostic intervention on fresh material prepared under the archived tag word. The endpoint comparison uses the physically retained sign projection followed by the native turn appropriate to that sign. The source and store outputs are read on that event. With separate specimens the operator instead acts on fresh test copies and only the product turn reaches the actual donor and store. The terminal material outputs differ under these two protocols. [Retained versus separate contact](../../../row_09/native_energy_transfer/PROOF.md) · [Native six-level implementation and clock normalization](experiment.py)

The incident read fixes the input to |k,0⟩, where k is 0, 1 or 2 rungs above its own sector’s cold line. A retained sign applies the projector (I ± SWAP)/2. The subsequent service preserves each measured eigenline, so the two possible output orders are (k,0) and (0,k). At k>0 the probability of collecting k rungs is 1/2 and at k=0 it is zero. The matrices used for all six seams, both sectors and every enrolled input are contracted directly; every omitted output bin has probability below numerical roundoff. The exact projector identity establishes conservation on each supported event. Summing a common constant per sector into the energy assignment leaves the recorded gain unchanged. The positive transfer is mediated by the retained comparison contact on matched stores. This is delivery from resident material to port instruments, with no outward distance or free propagation assigned to that contact.

The independent one-turn Ramsey banks measure each sector spacing on each seam against the observers’ clocks. The original polarized preparation has equal lower and upper probabilities in both sectors, so its mean excitation above the cold line is exactly one rung. Conditional on source sector z, the mean store deposit is therefore g_z/2, where g_z is the independently calibrated spacing. For a pair with fair single-port marginals and tag product X, the two fresh contacts are conditionally independent on the full word. The change in their product mean is (g₀−g₁)² Δ⟨X⟩/16. This identity follows by summing over the four tag outcomes. It predicts the sign and size of the held change. Each matched pair has the same correlation on these permutation-symmetric source arms. The predicted **sum** change is exactly zero under both source signs because neither individual sector frequency changes. Thus an outward joint reading can identify this cell’s overlap contrast while a balance of additive energy alone cannot distinguish it.

## Uncertainty and gravity scope

Each station took 2^43 simulated offers per source arm per named pair; the two external levels and signs have one joint record per offer. Full cell frequencies from the original preparation, the calibrated local clock phases and their uncertainties are retained. The code applies Hoeffding bounds to each sector pair’s per-original-offer rung means and rung products, propagates signed changes with a common calibration, and includes finite sampling of the original word cohort. All relevant means across the new two laboratories, seven panels, six edges and four tag pairs, together with the earlier Ramsey and word means, fit the 32,768-coordinate simultaneous 99.5% counting family. The replay regenerates the grouped counts and compares every recorded bin.

The measurements establish transport of finite, balanced work to companion receivers and transfer of a pair-source contrast into their *joint* deposit records on the same conditioned cell. They supply an independent operational readout of a source already known to alter that cell’s entropy and area at fixed reconstructed volume. They do not identify a conserved spacetime momentum flux, a stress tensor, an astronomical mass profile, or its ordinary gravitational coupling. Extending the link requires a finite implication for the same readout, preparation and proper geometry. The separate spectral Gibbs collar and transported-pair apparatus use other stocks.

## Metered controller work on the volume arms

The uncompensated source supplies independent clock-volume bounds at strengths ±1/64 and ±1/32. For those same preparations the acquisition keeps the ordinary veto and the intervention’s seam class, sign, admission, and refusal. One supplied work control pays an independently clocked ladder quantum on a retained plus sign from a matched seam. A second pays it on the corresponding minus sign. Each payment exchanges one rung from the supply to a receiver. Both arms keep the source and store outcomes fixed on every start. [Original volume calibration](../../row19_overlap/equilibrium_charge/README.md) · [Joint source flags and work counts](control-work.json)

At strengths ±1/32 the inferred negative slope of store plus controller work is **[−1.8070, −1.7154]** for the plus-paid control and **[+1.7155, +1.8070]** for the minus-paid control, in chart energy per cubed tick. Both stations resolve the opposite signs. The ±1/64 comparison gives the same sign reversal with wider bounds. The intervals combine both stations, the independent ladder read, the prior store bounds and the volume intervals. The union bound gives at least 97.5% simultaneous coverage. These controls demonstrate exactly which co-occurrence the work meter must join to the volume record. The complete veto-mask and intervention records reduce the contribution of fixed event costs to a signed retained-minus-refused contrast. Two independent renewal clocks on those same preparations give opposite volume changes after matching their ordinary lengths. The pressure inference requires that work contrast on the original controller and a proper-volume reading on the same strain. [Work-meter implementation](control_work.py) · [Full controller and volume replay](../controller_volume/README.md)

```sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error \
  -m model.candidate_laws.mamenas_visser.openwave.gravity_geometry.row26_stationarity.conditioned_stress.control_work
```

Replay the store acquisition from this directory:

~~~sh
OPENBLAS_NUM_THREADS=1 ../../../../../../../.venv/bin/python -B transport.py
~~~
