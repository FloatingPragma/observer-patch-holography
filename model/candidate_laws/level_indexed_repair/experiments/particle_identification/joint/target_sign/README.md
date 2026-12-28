# A fixed probe reads opposite signed work currents at one target

Station **32676884** received the same probe on its fourth receipt after three captures from the same source. The two observers at its fixed outlets F and W counted the payments they received with and without the probe. Their difference read **0, +1 and −1** for the three independently assayed ternary increments at the target. Changing the number of advance payments preserved this reading at all nine settings. [Registered comparison](PLAN.md) · [Paid records](books.json.gz)

**The observers.** Source F = 32676979 paid the initially empty target three times in seven issues. Target U = 32676884 then received zero, one or two direct admissions (k) and made zero, one or two advance payments (j). Unused admissions went to neutral spectators. Each arm had the same ten admissions, counting the last one that funded either probe P = 32676891 or a parked control. Before P issued, every live preparation still contained at least one of the three initially captured units, regardless of how indistinguishable units were assigned to the earlier payouts. P had received nothing from U. During interrogation only P's one issue and U's ordinary payouts to first refusal were permitted. The three physical outlets of U, in order, were F, W = 32676887 and P.

**Two independent measurements.** On disposable copies of each retained preparation, the 85-station door assay and the witnessed stock balance placed the entire live increment at U, relative to the same zero-dose captured reference. A separate run of affordable tasks to first refusal and one paid refill independently gave the available stock. The sign convention comes from the prior ternary calibration. Its measured stock coefficient is +1 at U and zero at all three outlets. Each preceding U payment advances the local door term by one while reducing stock by one. [Prior apparatus and calibration](../recurring_charge/README.md)

For example, after **one** advance payment the first fresh exit always went to W. The following counts are paid exits at U, each verified by the named recipient. The marginal outlet is the difference of port counts between two equal-budget preparations.

| U's measured increment | Stock before P | Exits with probe parked | Exits with probe incident | Marginal outlet |
|---:|---:|---:|---:|---|
| 0 | 2 | 1 | 2 | P |
| +1 | 3 | 2 | 3 | F |
| −1 | 4 | 3 | 4 | W |

**What the controls resolve.** Setting j = k held stock at three across the sign reversal. On every one of these incident shots U paid each outlet exactly once. Subtracting the matched two-payment parked control revealed which outlet gained a payment. Cold preturns that set the same ready door and parked both extra admissions elsewhere gave identical fresh probe words, including marks, and identical work prices. Directly depositing three units in place of the captured cohort reproduced the directions with the source mark absent. Removing both marks also preserved every direction. A genuinely empty U absorbed the incident payment with no payout. With the captured source withheld, one or two direct admissions already reproduced the positive and negative marginal currents.

**Interpretation.** For stock s ≥ 1 and ready door h, U makes s − 1 payments on the parked control and s after the probe arrives. The one additional outlet is door `(h + s − 1) mod 3`. The local ternary reading in this cell is `(h + s) mod 3`. Occupancy and door order account for the full differential work-current measurement, even with the original source absent. These two quantities determine the sign under the common calibration, so this instrument cannot reverse it independently while holding both fixed. An electric interpretation needs a separately calibrated charge-odd comparison, for example one using a common charged probe. Ordinary one-in/one-out elastic photon scattering on charge conjugates has even amplitude under charge reversal. The inertial mass and the identity of an individual grant behind the marginal payment remain undetermined.

Both receiver priorities and physical collars of widths 5 and 9 reproduced all 42 preparations and 84 probe and control branches. The mounted schedules and paid disposable instruments are specified in the acquisition. From this directory run

```sh
python3 -IBS read.py
python3 -IB acquire.py
```

The first command checks both ends of every current and recomputes the inventory using the standard library. The second repeats the experiment with the shared native runner and checks the archived bytes.
