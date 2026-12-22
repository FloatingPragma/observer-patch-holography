# Reading one light excitation in the reservoir

**IT'S NEVER ABOUT THE STATE, IT'S ALWAYS ABOUT WHAT OBSERVERS MEASURE, COMPARE AND RECORD AS SHARED AGREED-ON CONSENSUS FACTS.**

## The bath records a light mode before the parent read

Both lengths use the exposed full-duty short calendar with its original source, cut and injected-bath settings. The 22- or 44-dimer bath has its own physical mode reader. The lowest bath word is specified from the independently configured isolated bath reference. Its analyzer and its positive-time inverse use only the bath rails and local reference pins. Each exchange bit has an addressed native read and restore check, including both signs. [Observer laws and calibrations](bath_only.json) · [Native reader](bath_only.py)

1. Record the launch parent exchange sign. Then complete \(4n\) or \(9n\) periods with the connected source or the matched cut.
2. Shutter the first link and read the full bath exchange word. Retain the word with exactly the first isolated bath mode occupied.
3. Read the parent exchange sign on its separate rails. The two effects commute. Each bath analyzer rotation uses an even product of two bath strings, so the shared parent factor cancels. The bath reading therefore has the same joint probability in either order. [Finite projection proof](BathRead.lean)
4. Restore the selected bath word with the inverse analyzer and keep the source link closed. Read the signed aperture and complementary charges. The calibrated external probe returns in phase on zero charge. Read the four eligible diagonal Fourier labels and the complete bath vacuum on that same launch.

The parent exchange sign times the bath exchange parity gives the full guide parity. The single hot parent supplies the odd sign. The native whole periods preserve it. Selecting the lower parent in the hot arm forces the odd bath sign. Selecting the lower parent in the even cold arm forces the even bath sign. The exact cut retains the upper parent. The injected-bath control deliberately supplies odd parity outside the parent. The first bath word is an observable at the end of flight and can be recorded before any parent intervention. A comparison with the parent unread does admit cold bath-only hits, about 0.015–0.017 at 23 dimers and 0.0083 at 45. Those cold hits occupy the upper-parent branch. [Complete chronology and all arms](bath_only.json)

The first bath rail is degree five. Its idle return supplies \(g^{2n_{\rm left}}\) in place of the active \(g^{n_{\rm left}}\). A positive private wait of \(\arg(g)/32\) on that rail supplies \(g^{-n_{\rm left}}\). The ordinary degree-six right pin supplies the missing \(g^{n_{\rm right}}\). The physical four-rail columns check the compensated bath action, including the zero leakage within the stated error. The isolated bath clock includes the extra private wait. Independent ordinary contact integrals use the full native two-rail Hamiltonians across both half pulses, both private waits, and the intra pulse. The boundary reference has the same input rail-occupancy law for the mode and vacuum. The resulting ordinary energies are 0.0167305539 and 0.0084583115 against the independently read parent cutoff 0.0241453008. The same calculation reproduces the previous full-guide ordinary energies within \(6\times10^{-16}\).

| Whole guide | Hold | Lower excess per hot preparation on inherited bath | Lower excess per original herald launch on inherited bath | Lower excess per original herald launch on a product of independently prepared \(X=+\) bath dimers |
| --- | --- | --- | --- | --- |
| 23 dimers | \(4n\) | \(1.41769\times10^{-3}\) | \(7.08827\times10^{-4}\) | \(3.08964\times10^{-5}\) |
| 23 dimers | \(9n\) | \(1.49385\times10^{-3}\) | \(7.46909\times10^{-4}\) | \(3.33855\times10^{-5}\) |
| 45 dimers | \(4n\) | \(3.84129\times10^{-5}\) | \(1.91864\times10^{-5}\) | \(2.72357\times10^{-8}\) |
| 45 dimers | \(9n\) | \(3.85005\times10^{-5}\) | \(1.92302\times10^{-5}\) | \(2.47903\times10^{-8}\) |

Each entry rounds down the minimum over the two physical apertures. These bounds use calculated probabilities. The replay draws no additional counts. The amplitude budgets include source preparation, both bath analyzers, inverse restoration, the local meters, aperture error and native clock accumulation. Subtract the larger upper bound from the matched cold and cut controls. The original-herald denominator also includes both first rail outcomes, the exact one-half weight per parent sign and a native \(10^{-8}\) probability allowance on each compared arm.

The source link is deliberately closed for the bath read. The bath meter and restoration can exchange energy with the guide, and the calculation leaves work per selected launch unassigned. The observer effect for the first bath word precedes the parent read. A powered parity-preserving swap of \(\lvert-,+\rangle\) into \(\lvert+,-\rangle\) gives the same sign inference. If its isolated bath level costs more than the parent gap, the controller supplies the difference. The joint neutral and light result here concerns a guided excitation and this specified instrument. It is a new exposed continuation. The earlier all-band tape belongs to the earlier instrument.

## Independent review of the four-label reader

The independent audit reconstructs both principal phase spectra and all four bins by explicitly summing the 2,048 timer phases. It inverts binomial CDF tails, then intersects the constraints on the common detector-coupled amplitude. The smallest parent-conditioned difference after all herald launches and error allowances is \(1.4344213517\times10^{-8}\). All sixteen are positive. The strongest omitted-parent difference stays negative. Redirecting all four accepted vacuum counts into their same-label nonvacuum outcomes preserves the full denominators and fails the light gate. These results apply to the exposed simulated counts. [Independent replay](full_band_audit.py) · [Receipt](full_band_audit.json)

## Reproduce the observer comparisons

Run these commands from the workspace root with the RER Python environment. The first command reconstructs the native analyzer, the isolated energy calibration, the parent comparison and the complete same-event charge and absorption record. The second reads the original four-label tape. Each command writes its receipt to standard output.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
rer_dir=reverse-engineering-reality
row_dir=openwave/row_09
"$rer_dir/.venv/bin/python" -IBWerror "$row_dir/reservoir_read/bath_only.py" "$rer_dir" --compile-reader
"$rer_dir/.venv/bin/python" -BWerror "$row_dir/reservoir_read/full_band_audit.py" "$row_dir"
~~~

Run `lake env lean /absolute/path/to/BathRead.lean` from the RER Lean directory to check the compatible readings and lower-parent parity implication.
