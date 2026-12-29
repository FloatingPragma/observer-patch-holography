# Which grant powered the detected return at X? · OW-02 and OW-30

**Two grants at the same two sites produce identical paid notebooks everywhere outside X, although the grant responsible for the return changes.** An extra probe at X lets P identify which history it saw. This is a work measurement on the [optical capture already weighed at rest](../../../photon/charged_target/converted_pair/rest_probe/README.md). [Collider replay](https://ldc.floatingpragma.ai/?view=openwave&experiment=x-guide-grant)

### 1 and 2a · The return and the control

On matched preparations the optical source at 1940 deposits a unit at X (32676889) through D (32676894). The two senses of that flight take 5,167 and 5,169 paid contacts. X receives once. Set X's first outgoing door to R (32676866) on one preparation and to D on the other. The entire optical payment history agrees. R and P (32676871) both begin on empty books.

Give R one grant. Let ordinary repair run to clearance. Give X one grant and let it clear again. During these two releases every station can issue normally. The last column reads P when the second grant is withheld on a matched trial.

| X's first door | First release from R | Second release from X | Did P receive with only the first grant? |
|---|---|---|---|
| R | R pays X, X returns to R, R pays P | X pays D and the branch clears | Yes, on credit 1 |
| D | R pays X, X pays D and the branch clears | X pays R, then R pays P on credit 1 | No |

In the D-first trial the first release stops at 32676879. No station has spare work to issue another payment from that cut. One grant at X therefore suffices and is minimal for the rescued return on that arm. In the R-first trial P had already received before the added grant. Pricing both completed runs would give the same bill of two grants.

### 2b · Which notebooks distinguish the histories?

After the two releases, R has exactly the same seven native issue and receipt bytes in either case, `00 05 01 04 02 03 00`. Its first receipt is from X, and R immediately pays P. P receives from R and pays R back, `04 00`. D also sees the same receipt and onward payment, `03 00`. Across the entire simulated region **only X's paid notebook differs**. The paths after R's first issue are the same two branches in opposite orders. Those branches meet only at X. Every outside station therefore sees its own branch in the same order on both trials. Someone given both funding totals and all the final exterior paid books still cannot say which release produced P's first receipt. X can answer by naming the recipient of its first issue.

P can also answer without opening X's notebook, on these two enrolled preparations. After the two releases give X a third, identical grant. On the R-first arm X now pays R and R pays P a second time. On the D-first arm X pays D and P receives nothing from this release. To make the silent interval readable, a separate pilot (32676864) sends P a closing receipt after the challenge. That receipt arrives on **P credit 3 in the R-first trial and credit 2 in the D-first trial**. The unrestricted science releases have already cleared when the pilot makes its funded turn.

When X initially faces L (32676876), the initial grant also reaches P, but it returns to R through 32670725. R's incoming port distinguishes this detour. On the dark and diverted controls the first release ends at the vacant X for every initial exit. At fixed door, R and P nevertheless record the same complete three-grant and pilot books as on the optical trial. For example the dark R-facing opening gives P the closing credit 3, although the first return now needed the grant at X. The [independent optical witness](../../../photon/charged_target/converted_pair/witness_charge/README.md) can establish which preparation the challenge tested within its calibrated inputs. The short source gives the same crossed result as the long optical flight.

### What enters an energy measurement?

A spectrometer examining an individual return still needs to establish which incident event it is measuring. Here withholding the guide's second grant answers that question in work units for P. The two full histories consume exactly equal total input, even at the same sites. The decisive difference is whether the paid event at P depends on the grant at X. On either enrolled optical opening, P's third-grant comparison diagnoses that dependence from its own later receipt. The guide's physical momentum transfer remains unmeasured. The [two-energy recoil test](MASSES.md) additionally requires calibrated energies on the selected incident and returned projectiles, the corresponding angle and an independently isolated elastic encounter.

Run `python3 -IBS guide_work.py` to check the bilateral endpoint bytes against every recorded path and the earlier capture archive. In the law's Python environment, `python3 -IB guide_work.py --native` rebuilds all 24 schedules with two patch widths. [Local books and paths](guide_work.json.gz) · [Acquisition and independent reader](guide_work.py)
