# What the receiver sees if the controller can be reused

**2a · Same marginal, different available records.** D can recover the hidden flag on the [reversible launch family](TRANSPORT.md) if the sender can repeat the same controlled exchange. D need not be given the launch bit. The receiving team can then recover the original angular statistics on those same runs. The additional answer keeps the Fisher volume constant between the endpoints. An independent control bit fails this check.

**2b · Independent radial test.** Holding the echo setting fixed, the transferred contrast changes without changing the total return probability. The angular prescription and echo agree on the matched settings only. No choice of work normalization enters either test.

[Code](sorter.py) · [Archive pins and results](sorter.json) · [Tests](test_sorter.py)

## D can sort the trials without perturbing the sign

Use the same Level 202 homes D B A C H J. Each swap is two registered pulses. The original launch bit F is a retained **classical** record of the controller. Each conditional swap below uses the original choice. No new bit is drawn. No incoming radius or receiver knowledge of F is needed.

1. **At the far endpoint** F puts the neutral at A. Interchange C and the empty H, then ask the controller to repeat its AC switch. On the flagged trials this is the reverse leg. C is occupied exactly on F. Every unflagged AC input now lives on A,H, including arbitrary coherent alternatives. Original BD blanks remain outside.
2. **At the near endpoint** F puts the neutral at C. Instead interchange A and H using AC, CH, AC, then ask for the original flagged AC switch. A is occupied exactly on F.
3. Exchange the indicated seat with D by a fixed permutation, read D sharply and undo that permutation. Undo the controlled swap and the preparatory interchange. The D record survives. All other inputs are restored up to a common phase within each classical branch. This holds on the entire untagged four-site input space as checked by the two measured branch operators. Run the usual inside or outside analyzer. All six signed controls agree.

The extra exchanges can be performed as individually switched pairs. Each has zero net signed switch cost on this neutral sector by conservation of the live generator. Extra visits, preparation of the control, storing D's report and elapsed time require separate accounting. This is a new use of the controller, outside the passive sign detector. Replacing its switch bit by an independent bit of frequency $1/16$ on AC gives D rates $1/128$ and $15/256$ per AC input at the two centres. The reused controller gives $1/16$ at each.

## What changes in the metric?

On the two endpoint families the unflagged conditional mean is the same $13e_Z/15+(16/15)u$, where $u$ is a small Cartesian displacement. The tagged alternative has zero derivative. For each terminal axis, include D's extra answer and all primary blanks. The optimal Fisher coefficients per primary divided by $q$ are

| Available answers | Near X,Y,Z | Far X,Y,Z |
|---|---|---|
| Ordinary angular survey | $1,1,16/7$ | $1,1,64/15$ |
| With the repeated switch and D's report | $16/15,16/15,30/7$ | $16/15,16/15,30/7$ |

The [survey](../sky/METRIC.md) uses the first detector. Its axes are calibrated on separately prepared poles. The small displacements in the launch family give exactly the same slopes by linearity even though the pole launches themselves do not have that flag mixture. The second detector accesses a larger record. Its local volume ratio is unity, versus $\sqrt{28/15}$ for the first. One must specify which operations the observer can perform before taking a maximum of distinguishability.

## Cross the two preparations with the two apertures

At $p=q=1/2$ use the two launch centres on the [echo circuit](../sky/balls.py) and its prescribed BD bypass. Evaluate both aperture words independently of the launch flag. The registered transfer block $K$ from AC to DB obeys $K^\dagger K=r_{\rm word}^2 I$ for both words. This equality holds on any AC preparation. The script computes the full block as well as both tagged mixtures.

| Echo word | Before | After |
|---|---|---|
| 01 | $9/32$ | $9/32$ |
| 0001011 | $49/128$ | $49/128$ |
| Forecast from angular contrast alone | $9/32$ | $49/128$ |

The crossed discrepancies are $\pm13/128$. The [equal-volume survey](../sky/balls.py) changes admission as well as radius and supplies a matched aperture. This control holds admission fixed to isolate the switch. It rules out interpreting the total echo as a detector of the moved cell at fixed settings. A controller could separately set the aperture from an independently learned contrast. That is another operation.

The [signed work ledger](BANK.md) remains valid for the stated matched comparisons. A derivative in the BD weight reweights mutually exclusive launches. An individual moved launch is always on AC. Thus that derivative alone does not show a measured BD energy carried by those particular trials. A pressure inference still requires an independently justified energy allocation, a common material cell and a mechanical calibration for the chosen receiver's volume.

From RER run

```sh
.venv/bin/python -B -W error -m model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.skystress.sorter
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v5/research/holography/common/settled/skystress
```
