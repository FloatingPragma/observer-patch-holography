# The same charge seen on 200 local clocks

**The holders can agree which contacts have happened without a final alignment operation.** The [neighbouring echo times](priority_echo.md) predict a different stopping count for each participant. On the checked release the resulting position probabilities reproduce the eleven-layer analysis. A mistimed comparison can count a single charge as .968 or 1.042. All six correctly assembled comparisons give a net shift away from the pulse launch at the last stop.

[Positions, appointments and controls](relay_slice.json) · [Calculation](relay_slice.py) · [Independent uninterrupted replay](test_relay_slice.py) · [Numerical checks](test_relay_record.py) · [Finite clock proof](RelaySlice.lean) · [Ruler proof](CutRuler.lean)

## 2b · What counts as one comparison?

Use the [wide pulse](wide_push.md) and its blank, Level 4, seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. These are simulated follow-ups. Use the [200 holders](../rest_reference/step.json) in path order, each counting continuing writes from release, including waits. No pilot is present during a charge trial. The [tagged returns](priority_echo.json) predict this timing on separate copies.

A comparison includes a prefix of each observer's history. Every contact must appear on both sides or neither. This is a finite cut of the agreed causal order. At the chosen local count ask whether the observer holds 5. Estimate each probability on fresh matched releases. Keep the original contacts running through the last appointment. Each lower position must be counted once across the resulting distribution.

**Derivation.** Let \(d_i\) be the recorded wait to the right service, \(B_i\) twice the offset from the [launch comparison](priority_echo.md), \(B_0=0\). For the contact on edge i at write t define
\[
 z_i=2t+B_i-d_i,\qquad B_{i+1}-B_i=5-d_i-d_{i+1}.
\]
Its two doubled time labels are \(z_i+d_i\) and \(z_i+5-d_{i+1}\). Both lie strictly between \(z_i\) and \(z_i+5\). The next right contact is at \(t+d_{i+1}\), so its interval starts at \(z_i+5\). Repeating an edge adds ten. Consequently at boundaries \(T=z_0+5k\) the local counts
\[
 n_i(T)=\left\lfloor (T-B_i)/2\right\rfloor
\]
agree on including every contact. Each half step adds one parity of links. [Lean](RelaySlice.lean) proves the interval, inclusion and parity statements. T labels a family of comparisons. It is reconstructed from the relay protocol and introduces no global time.

## 2a · Test the prediction without changing the release

On this calendar \(z_0=1\). Choose \(T=31+10s\) for sweep s. The whole-period offset selects the reference of the supplied inverse preparation. At s=0 the local counts range from 5 to 26. Every holder's ordered list of contacts up to that count equals its list in the [eleven-layer alignment](../transfer/calendar.py). This is an explicit check on all 200 lists. Thereafter the cut advances five writes per sweep and includes alternating even and odd contacts. The gate products agree because different interleavings of those lists differ only in the order of disjoint turns. Electric phases on this sector are common.

The reported distributions therefore also follow by applying the alternating turns to the aligned input. The inverse preparation remains supplied. **Only the terminal alignment is removed.** It costs a longer record horizon. The last comparison at s=44 uses counts 225 through 246, instead of the uniform stop 220. Taking T one half write earlier changes 93 local counts by an idle wait and keeps the same comparison. For d=22 and the plus lower, an independent simulation of all native turns through write 246 reads the 200 terminal probabilities at these earlier appointments. The live and blank distributions each agree with the alternating calculation to within \(2\,10^{-14}\) per slot.

| Doubled comparison label | Contacts included at just one end | Sum of local lower frequencies on blank |
|---:|---:|---:|
| 469 | 54 | .96787936 |
| 470 | 0 | 1 |
| 471 | 0 | 1 |
| 472 | 59 | 1.04176769 |

The control uses the same plus lower throughout. A sum of one alone would not prove consistency. The contact check supplies it. The comparison can be scheduled at 470.5 without changing any count if each error in \(T-B_i\) is strictly below .5 in these doubled units.

## Does the common comparison point inward?

Assign each link half the sum of its directed travel times, \(r_i=(5+d_i-d_{i+1})/2\), excluding the far turnaround in the immediate relay convention. Normalize by the whole length 497.5. The mean change from blank, positive away from the initial source, is

| Separation in launch cells | Plus lower at s=44 | Minus lower at s=44 |
|---:|---:|---:|
| 22 | +.000120810 | +.000154064 |
| 28 | +.000078926 | +.000096184 |
| 34 | +.000043121 | +.000050414 |

At s=0,1 the exact differences vanish by disjoint support in the alternating calculation. At 44 the contrasts in probability of being to the right exceed .00016 on cuts 64…80 and −\(10^{-12}\) everywhere else. Thus the [monotone ruler argument](wide_push.md#2b--can-a-different-ruler-or-clock-rescue-sustained-inward-motion) also applies here.

For a separate sensitivity test keep these same appointments and price each link anywhere between one and \(r_i\), with a common choice on live and blank. This permits counting some of the local wait as processing. For contrast \(B'_i\) at cut i the mean numerator is at least \(\sum_i\min(B'_i,r_iB'_i)>.00869\). The length is at most 497.5. A simultaneous absolute error of \(10^{-6}\) per contrast would still leave a positive shift exceeding .0000164. These are calculated expectations and precision targets.

**Scope.** This rejects a concave live-minus-blank trajectory from the first comparison to the last on this family of common rulers, under any common increasing retiming. The movement is relative to the launch side in an ordered guide. A [source-dependent change of ruler](moving_ruler.md) is a different hypothesis. The records establish neither proper distance in three dimensions nor geodesic motion of a test body. The [current](../row_23/priority_action.md) responds to the lower meeting the mark. The [return phase](../row_27/priority_phase.md) changes with the pulse even where the lower cannot contribute. To infer gravity the observers still need an independent physical range and a relation from the calibrated source to free fall and optical readings at a strength fixed before observing either.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.relay_slice` from the repository root.
