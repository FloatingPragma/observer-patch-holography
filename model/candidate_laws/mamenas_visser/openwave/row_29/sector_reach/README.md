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

From the research checkout:

```sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 .venv/bin/python -B -W error \
  -m model.candidate_laws.mamenas_visser.openwave.row_29.sector_reach.measure \
  '/Volumes/My Passport/OPH Universes/mamenas-visser-formation-20261129/protocol.json'
```
