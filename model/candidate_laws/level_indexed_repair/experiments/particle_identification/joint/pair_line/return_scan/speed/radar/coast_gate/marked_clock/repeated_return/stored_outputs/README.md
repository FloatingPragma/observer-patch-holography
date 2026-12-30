# What can the optical receivers deliver after the source stops?

**On a prepared Level 202 flight, each of two receivers that started empty received 4,096 payments directly from X. After the source stopped, each delivered 4,095 ordinary payments to its neighbours and kept one unit.** A selected payment from either receiver reduced the price of the same restored job at X from eight grants to seven. These are measured transfers of usable work. Converting them to incident photon energy requires a separate calibration of the receivers and the guide. [Preparation](PLAN.md) · [Signed books](books.json.gz) · [Independent reader](read.py)

### How the receivers settle their accounts (2a, 2b)

X (32676889) first receives the original flight from 1940. J (32676876) then receives 32,768 source grants, one per admission. J and X serve their actual next contacts in the established order. B (32670739), D (32676894) and R (32676866) retire their old residents before illumination and hold their outgoing service. D and R take payments only from X. B sees triples of receipts from J and keeps the second of each triple. J’s own book identifies this as a payment made immediately after X sent work back to J. The recorded exposures reproduce the original eight-admission word 4,096 times in each launch sense. [Original optical cycle and interception control](../README.md)

The source now stops. The three receivers are released to ordinary service with zero additional grants. A collector at each actual payee retires each arrival before it can circulate. We count each payment once, on its first receiving book. Each full bank sends 1,365 payments to each of its three neighbours. The unspent unit stays at the bank. All three banks recover their original next door. The two launch senses and collar widths 3 and 4 give identical signed books. One unused contact at exterior collector 32670742 is absent from the narrow chart.

| Control | Reading after shutdown |
| --- | --- |
| Neither source nor replacement pays | All three banks remain silent. |
| D signs all its incoming payments but retires them during illumination | D pays zero. The price of the original restored job rises from seven to eight grants. |
| Replace D’s withheld inputs after shutdown with 4,095, 4,096 or 4,097 grants | D pays 4,094, 4,095 or 4,096 jobs. Equal replacement reproduces every discharge word. |
| B keeps the first instead of the second receipt of every triple | None of B’s selected payments follows a reversal. B delivers the same 4,095 jobs. Comparing the gate’s chosen ordinal with J’s book identifies which inputs were kept. J and B have identical signed exposure books on the two settings. |

In the separate terminal test, remove X’s original resident after shutdown. At X’s physical inlet keep the 683rd payment from either R or D. These are credits 13,654 and 13,655 respectively on X’s book. Collect every other arrival. At the chosen inlet that single unit saves one grant on the six-stage job signed by W and its payee. Collecting all the arrivals costs eight. The winning offers restore the same holdings, ready doors and next service lane. This compares a genuine output to an empty control on the original work standard. Pooling the inputs leaves the ancestry of an individual saved unit undetermined. [Six-stage standard](../../../../../../../../../energy/rest_pair/optical_x/README.md)

### What would these payments imply for a free electron?

Consider collinear incident photons, an initially resting target that survives the campaign, and a closed energy and momentum balance at X. Choose units with light speed one. Its initial energy minus forward momentum is its rest energy. Each straight-back photon removes twice its energy from that balance. A side ray removes at least 17/13 of its energy **if** the corrected work bearings give its physical direction. The earlier bearing survey used separately mounted copies of the unbanked cycle. Applying that chart with all three receivers held is part of the physical premise. The final massive target has strictly positive energy minus forward momentum. [Recoil inequality](../RecoilCycle.lean) · [Measured bearings and their physical premise](../bearings/README.md)

Let each directly illuminated side receiver certify net incident radiative energy of at least 4,095 times a common value *w*, allowing for work supplied by the apparatus, conversion gain and losses. For an assigned 511 keV target the two side receipts alone require *w* < 7300/153 eV, about **47.71 eV per exported job**. If the backward ray also certifies at least 4,095 times *w* at B, the limit is 730/27 eV, about **27.04 eV**. These are thresholds for an independent calorimeter. The numbers omit the units left at the banks.

The empty banks and the shutdown control account for every native unit exported. A detector that uses incoming signals to release physical energy from the mounting could still give the same bills. B additionally needs an energy balance across J. A positive net radiative lower bound, or a finite theorem forcing it from the calibrated work on this same preparation, would make the thresholds usable for particle identification. The measured work alone leaves the photon energy and X’s mass open.

### A recoil test without an absolute unit or a perfectly free target

Use one lab frame. Let $U$ be an independently measured **upper** bound on the energy minus forward momentum (in energy units, $E-cp_\parallel$) supplied by the incident beam and the guide together over the entire exposure. A collinear photon beam supplies zero of this component. Each side bank must separately certify at least $4095w$ of radiant energy from X. With a surviving massive target initially at rest, the budget then requires

$$Mc^2 > 10{,}710w-U.$$

An independent upper bound on $Mc^2/w$ and an upper bound on $U/w$ can therefore test the interpretation using dimensionless ratios alone. If B also certifies $4095w$ from actual backward photons, the coefficient becomes 18,900. These comparisons require the same physical frame, bearing calibration and bounded detector contributions specified above. [Finite budget and material-support control](GuideBudget.lean)

Measuring zero work supplied by the guide would leave its impulse open. For example, let an incoming photon of energy $e$ along $\hat z$ leave with the same energy along $\hat d$, with the target still at rest. A support delivering momentum $\mathbf K=(e/c)(\hat d-\hat z)$ supplies exactly the missing momentum. A finite material support starting with momentum $+\mathbf K/2$ and ending at $-\mathbf K/2$ has exactly the same kinetic energy at both endpoints. Its momentum transfer still supplies the required component of the budget. This is a kinematic alternative on the measured directions. It specifies the independent guide measurement that would distinguish it.

Run `python3 -IBS read.py` to read the signed records and `python3 -IB acquire.py` in the native environment to repeat both collar comparisons. [Acquisition](acquire.py)
