# How many preparations can B tell apart?

**The four stationary frequencies classify two groups of issuers at each of two field settings. A single additional probability at B separates all twelve panels.** Count four is the earliest for B's local charge and occupancy reports. If A and B can compare exchange signs together, count three suffices. These statements concern probabilities on fresh copies with the local counts aligned at release.

[All twelve probabilities](discrimination.json) · [Terminal scan](discrimination.py) · [Independent intervals](discrimination_test.py) · [Eligible issuers](eligible.md) · [Stationary comparison](README.md)

## Which frequency should B look for?

These are the differences between the first ordered phases in the two neutral order sectors, in radians per two continuing counts. The same issuer contributes once at each **supplied** setting f. The two rows per setting account for all 164,592 eligible issuers. The archive supplies the sharp preparations. The later detector probabilities are model predictions.

| f | h | Panels | Issuers | First difference | Highest pair difference |
|---:|---:|---|---:|---:|---:|
| 0 | −3 | 00, 02, 04, 10 | 103,261 | .862171572 | .862171572 |
| 0 | 0 | 06, 08 | 61,331 | .797652173 | .898619066 |
| −1 | −3 | 01, 03, 05, 11 | 103,261 | .871464008 | .837408111 |
| −1 | 0 | 07, 09 | 61,331 | .815914539 | .883484476 |

The four first differences are separated by at least .00929243. With that line correctly identified and the given phase convention, absolute frequency error below .00464 separates their centres. Other transitions occur in the same detector. In particular the first row superposes two contributions. See the [finite windows](README.md#did-the-line-reach-b) for the actual line check.

The two sweep factors are invertible. Reversing their order conjugates their product, preserving its spectrum. Changing the initial sharp label selects different overlaps. Consequently h and f determine the gap spectrum here. The initial holder and visit order change the terminal probabilities even when every frequency is shared.

## The shortest comparison

The replay keeps the smallest computed gap. Adjacent pairs within
2 × 10⁻¹¹ of this gap share the same reported resolution. The receipt
lists the first pair in panel order under `nearest` and any other
pairs under `also_nearest`. Changing the last digits can exchange
their numerical order. This convention leaves the probabilities and
discrimination thresholds unchanged.

Read B's probability of a negative charge. This also asks whether the lower reached B. Use a separate terminal copy for each trial. The smallest separation below ranges over **all** panel pairs unless a field is specified.

| Terminal question | Count | Separation exceeds | Sufficient absolute error per reported probability |
|---|---:|---:|---:|
| A–B odd exchange sign | 3 | .00251 | .0012 |
| B negative, f = 0 known | 4 | .01460 | .007 |
| B negative, f = −1 known | 4 | .00489 | .002 |
| B negative, either field | 4 | .000134 | .00006 |
| B negative, either field | 6 | .00367 | .0018 |
| B occupied by a neutral upper, either field | 20 | .02379 | .011 |

A neutral upper is occupied with no negative charge. If using two separate probabilities at count twenty, subtract the negative probability from the occupied probability. Absolute errors of .005 on each give at most .010 error after subtraction. The interval calculation uses direct two-word rotations on the six possible words. The margins assume repeated copies of one sharp preparation with fixed settings and exact count alignment. An unknown mixture can imitate a single panel in one probability. A single yes or no outcome cannot determine a probability.

**Why B needs four counts.** Compare 04 and 08 at f = 0. Both start with the lower at H, upper at A and vacancy at B. A–H acts first. The electric detuning of that visit changes sign but the two transfer probabilities coincide, since they depend on its square. At count two, A–B acts with the same f. The two paths through the first visit differ at H, so they contribute incoherently to all the stated B probabilities and the joint A–B sign at this stop. At count three A–H acts again. It leaves the probabilities at B unchanged. Thus even the full collection of earlier local charge and occupancy reports on fresh copies cannot separate this pair. The joint A–B sign is sensitive to the restored interference. Panels 05 and 09 give the same obstruction for f = −1. This minimum is for the listed terminal readings with no intervening look, preparation change or separate field readout.

## Which alternatives remain?

* **Same panel.** Renaming the three holders leaves the entire local process unchanged given the same panel and fixed exterior convention. Distinct archive addresses remain distinct. No such time series selects one of the issuers in that panel.
* **Lost phase.** Copy every position after every visit. The A–H detunings for h = −3 and 0 are opposites. Each two-word transition matrix after copying depends on the square of the detuning. A–B uses the same f in each pair. Thus 04 and 08, 05 and 09, 06 and 10, 07 and 11 have identical marked position histories at all counts. Each fully dephased word has odd probability 1/2. This statement does not include reading the fields themselves.
* **Lost launch alignment.** For 02 versus 04, or 03 versus 05, the former starts with one extra A–B visit while the lower stays at H. It changes only a common phase and a relative phase of the even and odd sectors. Charge readings of the lower sum their intensities without an interference term. After dropping that first visit every lower location probability then agrees at all later corresponding stops. The occupancy signal retains the order information.

For context the numerical scan also selects the largest minimum separation of each detector among counts 0 through 13,952. B's occupied probability at count 5,220 gives .0452389. The negative probability at 6,366 gives .0374908. These are searches over the exact model predictions with the stated clock, distinct from the interval checks at the short stops. The same upper, lower and vacancy participate throughout. An additive upper price remains invisible.

From the research root run

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.rest_reference
.venv/bin/python -B -W error -m "$p.discrimination"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.discrimination_test"
~~~
