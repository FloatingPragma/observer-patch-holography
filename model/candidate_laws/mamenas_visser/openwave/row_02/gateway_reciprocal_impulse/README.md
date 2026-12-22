# Reciprocal impulse on the coherent gateway release

Two simulated stations jointly read the material and support Fourier bins after acting on the coherent gateway output. The release comes from the same 240 level 12 and 13 [My Passport donor excerpts](../charged_gateway_phase/README.md) and uses the same [archived exit](../gateway_exit_continuation/README.md). The banks keep 197 eligible exits, 39 gateway refusals and four exit refusals. Retained arrival histories keep both launch phases and the full recorded signs.

Each station supplies a five-position displacement chart with the two release sites at neighbouring positions. The instrument retains both internal orbitals as unmeasured references and reads the support separately. Independently prepared phase standards identify all five signed bins on each reader. The two recoiling records share this chart step as their unit.

| Comparison | Observer record |
| --- | --- |
| No pulse | An earlier spatial fringe predicts all five material frequencies conditional on arrival. The largest difference is 0.000844 across the two stations and both phases. |
| Opposite paired pulses | The joint frequencies match the shifted reference frequencies. A positive pulse shifts the material by +1 and the support by −1. The negative pulse reverses both shifts. |
| Guarded pulses | The aperture accepts material bins −1, 0 and +1 without reading the individual input bin. The measured fraction of arrivals admitted in the zero-kick guarded banks is 0.90530–0.92294. Every admitted pulse uses ordinary signed bins in the declared range. |
| Unguarded pulses | The wrap bin has a simultaneous lower frequency bound of 0.03669 per arrival across both signs, stations, phases and eligible exits. |
| Material-only pulse | The material spectrum shifts one bin. The support stays at bin 0. |
| Copy the exit address | The unfiltered spectrum agrees with a uniform five-bin distribution. The guarded spectrum agrees with a uniform three-bin distribution. |
| Immediate positions | The position frequencies of the material and support agree for the three guarded pulse settings. |

The record has 9,456 comparison banks of 67,108,864 simulated original starts each. Each bank keeps the arrival history, route loss, aperture refusal and paired detector bins. The replay checks the exact Fourier shift within each history. The count comparisons pool histories and use simultaneous 99% radii conditional on arrival or admission. The profile comparison adds the earlier fringe radius divided by five, the largest coefficient of that fringe in any bin. Both sets of bounds allow for more comparisons than were used, and the combined error budget is below 1%. Each station's independent count seed and both reference calibrations are saved with the banks.

The finite Fourier shift identifies the joint output with the independently read no-pulse distribution shifted by \((a,-a)\) on the declared chart. The two final bins are read together. The [closed impulse theorem](../../row_09/closed_impulse/Impulse.lean) conserves the sum of cyclic bins. The [guarded lift](GuardedImpulse.lean) proves conservation of the ordinary signed sum on the accepted domain. The theorem and the joint readings together establish reciprocal signed impulse on the supplied chart for the live gateway charge. The prior [gateway guide reading](../gateway_recoil/README.md) resolves a guide energy increment. The remaining mass-shell premises are a physical linear-momentum calibration and a free-material rest-to-moving energy increment on the same release.

[Design](DESIGN.md) · [Joint counts](records.json.gz)

Replay from the research repository root.

```sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error \
  -m model.candidate_laws.mamenas_visser.openwave.row_02.gateway_reciprocal_impulse.measure
```
