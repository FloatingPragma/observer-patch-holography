# Ordinary polarization response on the formed level-202 slice

The held level-202 owner's ordinary product-delivery channel has no direct polarization response in another owner. Its eleven first-triplet ports form one candidate response component. Its single second-triplet mark, port 10, belongs to a singleton. The (Q_p=0) gateway geometry alone would admit a 24-port component spanning two owners. The protective sector records cut the only geometrically active exit of the central owner. The full boundary includes two antipodal exits and the nonantipodal exit from port 10 to a first-triplet port 8. [Complete census, boundary and detector records](results.json) · [Verified 48-sweep level-202 formation](../../row_11/long_slice/README.md)

The census uses the previously deposited radius-16, 409-owner native trajectory. It checks the two endpoints of all 576 gateways inside that core, including equality of their 48 shared eight-shot words. There are 384 antipodal gateways, 112 nonantipodal gateways with opposite protected sectors, and 80 nonantipodal gateways with equal sectors. The central components follow certified native reciprocal links independently of the radius of that core. The receipt includes every boundary contact of each component and both record addresses. A nonantipodal same-sector gateway is a candidate channel. Its material response still depends on the preparation and the observer's detector.

## Independent receiver arms

Choose the first reciprocal core address in each of three control classes, with the held central owner preferred wherever possible. For the antipodal control also require equal protected sectors. Reconstruct the waiting ray from the first polarization and all 48 public formation banks. Both terminal clicks agree with the replay at that address. Two simulated stations compare independent source launches in the same protected sector. They choose a source parallel to the waiting ray or orthogonal to it where the sectors agree. Where the sectors differ, they use the recovered source ray and a calibrated orthogonal ray in its own sector. Both source arms have 4,194,304 original starts per station. Each observer reads whether the waiting ray turns away from its initial reference, and retains all nine possible negative-sign counts in the eight-shot booking bank. [Acquisition and audit](measure.py)

| Gate and sector calibration | Exact blind receiving click probabilities in the two source arms | Measured click differences, stations I and II |
| --- | --- | --- |
| Central antipodal, ports 1 to 2, both first triplet | (0,0) | (0,0) |
| Central nonantipodal, ports 10 to 8, second to first triplet | (0.325418,0.325418) | (+0.000147,-0.000237) |
| Held nonantipodal, ports 10 to 8, both first triplet | (0,0.128071) | (+0.128076,+0.127984) |

The simultaneous 99% allowance on each difference is 0.002415, rounded up. The positive arm resolves a change of the receiver's own polarization. The same-sector antipodal booking sign bank resolves the change to its source, with negative-shot probability changing from 0 to (1/2). Its delivered material is unchanged. The opposite-sector gate turns its waiting stock with nonzero probability in both arms. Its entire joint booking-count and click distribution agrees between the two source arms.

## Exact implications and scope

For antipodal port labels the mean generator and commutator are exactly zero on both triplets. A sharp-sector waiting register is therefore fixed at every booking setting. Fresh comparison of an opposite-sector pair always has squared overlap zero, so the negative-shot probability is exactly (1/2) for every source polarization. The distribution of the full bank and hence the product service of the waiting register are independent of the source choice. The central boundary contains only these two types. For a fixed source-independent calendar, couple the ordinary comparison draws in the exterior and ignore the antipodal boundary signs in the receiving decisions. Each external update preserves equality of the exterior receiving stocks by the two cut identities. An induction extends the central exclusion to every finite stop with the same sector words and ordinary separate delivery. Broadcasting and acting on a cut sign, retaining the joint compared stocks, or leaving the specified protected sectors changes the premises. [Why a booked polarization notice and transported material differ](../../row_30/polarized_front/README.md) · [Neutral transfer on a retained joint comparison](../../row_11/particle_control/README.md)

The 80 candidate gates and the positive polarimeter control concern fresh ordinary product service on the tested material. The comparison supplies two source reference settings, and measures changing remote counts against the same prepared waiting stock. It supplies no momentum label, remote coherence, electric-current emission or independent light-speed reading. Those measurements are needed for a native photon identification on these or other gates. [Same-mode Maxwell hypotheses](../../../../../../Lean/Screen/LightSignalMaxwellComposition.lean)

## The first sweep across the archived pilot

The 100,234-owner level-202 pilot gives 149,769 gateways with both endpoints in the recorded core. Replaying the first sweep reproduces all 149,769 shared gateway banks and all 2,405,616 recorded detector bits. The comparison holds the internal bookings, gateway sign banks and detector draws fixed, then withholds the gateway turns. The counts are detector bits that change at a gateway endpoint. [First-sweep replay](first_sweep.py) · [Counts and archive fingerprints](first-sweep.json)

| Gateway class | Shared gateways | Banks with a minus outcome | Changed bits, reader A | Changed bits, reader B |
| --- | ---: | ---: | ---: | ---: |
| Antipodal | 99,846 | 91,485 | 0 | 0 |
| Nonantipodal, opposite sectors | 24,769 | 24,666 | 12,233 | 12,224 |
| Nonantipodal, same sector | 25,154 | 16,585 | 5,934 | 6,016 |

Opposite-sector banks are fair for every source polarization in the committed sector. The 24,457 changed detector bits on these gateways establish a local effect of the booked turn. The receiving click law is invariant under changes of the neighboring polarization within its sector. For same-sector nonantipodal gateways, the replay also compares a source aligned with the waiting stock to a source orthogonal to it in the same sector. Marginalizing over all eight-shot counts gives a change in click probability of at least one percentage point at **49,404 of 50,308** receiving endpoints. The median absolute change is **25.84 percentage points**. These are exact finite-bank forecasts for two specified source preparations, calculated on the archived waiting stocks. An independent experiment can use those preparations to test whether the source distinction reaches a second gateway or survives in two transverse components. [Finite source-response implication](../README.md#why-the-second-transverse-response-vanishes)

Run against `pilot.records.npz` and `pilot.topology.npz` from the [archive guide](../../../../../../docs/research/LSS202_DATA.md).

```sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B -W error \
  -m model.candidate_laws.mamenas_visser.openwave.row_29.sector_reach.first_sweep \
  "$WORK/pilot.records.npz" "$WORK/pilot.topology.npz"
```

## Two gateways on held level-13 and level-202 routes

Both archived preparations give a source-dependent comparison at the far gateway and a source-independent far material detector. The experiment reconstructs the three owners' waiting preparations at the first internal stop, verifies the archived readings and reciprocal gateway records, and supplies a four- or five-contact calendar along the enrolled route. The continuation uses fresh eight-shot bookings at both levels. The level-13 archive's initial internal pass uses one-shot bookings. [Reconstruction and acquisitions](two_gateways.py) · [Full observer count banks](two-gateways.json)

At the source, two orthogonal polarizations in the waiting stock's sector have the same initial overlap with the receiver. The aligned source makes every first-gateway sign positive. Each orthogonal source gives probability one half per shot for a negative. A held arm uses an orthogonal source and keeps its first comparison while withholding the turn. The relay then makes fresh comparisons on its internal path. Each endpoint on the second gateway has an antipodal generator, so that comparison can respond to the relay and the material turn is exactly the identity. The two orthogonal source arms give identical count laws at all stops because their first count laws agree. Marginalization over the complete nine-outcome bank at each contact gives the predictions.

| Archived route | Relay ports in order | Far comparison event | Forecast change, percentage points | Range across both orthogonal arms and both stations |
| --- | --- | --- | ---: | ---: |
| Level 13 | 10 → 7 → 8 → 3 | Zero through two negative shots | +0.1084 | +0.0996 to +0.1082 |
| Level 202 | 8 → 1 → 0 | Four through eight negative shots | +0.1772 | +0.1752 to +0.1820 |

The event bins are selected by the forecast before the independent count banks. Each simulated station accumulates $2^{27}$ starts per arm and route by grouped binomial and multinomial sampling. The simultaneous 99% difference allowance is 0.03614 percentage points. The held-first-turn comparison and all far material click contrasts lie within that allowance of zero. Every one of the 100,234 pilot core owners has exactly one nonantipodal gateway, including its contacts to the halo. Any route through two distinct gateways of one such relay owner contains a zero-turn gateway. The next same-source comparison is to enroll a retained joint receiver at that gateway and compare independently prepared source orientations with equal first-bank statistics. [Retained single-contact phase and copied-axis control](../level202_reach/README.md#a-coherent-receipt-on-the-same-inert-gateway)

```sh
USB='/Volumes/My Passport/OPH Universes/mamenas-visser-formation-20261129'
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B -W error \
  -m model.candidate_laws.mamenas_visser.openwave.row_29.sector_reach.two_gateways \
  "$USB" "$WORK/pilot.records.npz" "$WORK/pilot.topology.npz"
```

From the research checkout:

```sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error \
  -m model.candidate_laws.mamenas_visser.openwave.row_29.sector_reach.measure \
  '/Volumes/My Passport/OPH Universes/mamenas-visser-formation-20261129/protocol.json'
```
