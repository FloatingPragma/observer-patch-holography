# Can an observer measure radius from a field?

The experiment tests one angular channel. A receiver uses two signed field amplitudes to estimate how far along a specified interval a source lies, then predicts a third reading at that receiver and compares measurements at the opposite end. A complete three-dimensional scene would also need calibrated bearings across multiple angular channels. The calibrated wave and the isolated-path experiment below resolve radial positions. On the unchanged Reciprocal Seam v3 sphere, the tested material response reaches the booked neighbour and the sharp report reaches both receivers.

## What grows from each observer’s perspective?

For an observer \(O\), let \(C_O(k)\) contain the sharp origin facts retained by local version \(k\). Versioned union gives \(C_O(k)\subseteq C_O(k+1)\). On a fixed enrolled graph, each reachable origin first enters at its shortest enrolled distance from \(O\). The difference \(C_O(k)\setminus C_O(k-1)\) is therefore an observable shell in repair steps. At the same version the observer retains the earlier shells. Neither the induction nor the shell count specifies angles, proper lengths or a metric expansion rate. [First-receipt shell theorem](../../../../../Lean/Geometry/ObserverReceiptShells.lean) · [V3 union rule](../../SPEC.md) · [Recentring the same recorded events](radial-lags.json)

On the complete 80-observer sphere, observer 7’s first three shells contained 1, 3 and 6 origins. Observer 64’s contained 1, 2 and 4. Thus at version two their retained catalogues contain ten and seven origins respectively, on identical native wiring. [Full first-receipt archive](../runs/level1-seed2026120113.npz) · [Archive verification](../runs/replay.py)

In an effective, locally flat light-cone picture the observer receives at time \(\tau\). For prompt light and a common inertial time convention, events emitting at time \(t_{\mathrm e}\) lie on a shell of radius \(c(\tau-t_{\mathrm e})\). Progressively earlier emission times give progressively larger shells at that **one** reception time. Advancing the observer’s clock gives a new past cone. A single radius per clock reading describes a moving surface; a volume at a given moment allows multiple radii in each direction. This geometric picture adds a light-propagation law and a clock calibration to the measured record order.

## Finite implication

Take a Dirichlet interval of length \(L\), one calibrated angular channel, a localized positive source at \(0<r<L\), and a common phase reference. Let the detector gains \(g_n\) be known and nonzero. Let \(b_n=y_n/g_n\) denote its signed, gain-corrected readings. The source model is \(b_n=B\sin(n\pi r/L)\) for \(n=1,2,3\) and a single unknown brightness \(B>0\). The first two coefficients alone determine the fractional radius. The third has a predicted value with no remaining source parameter.

\[
q=\frac{b_2}{b_1},\qquad
\frac rL=\frac{1}{\pi}\arccos(q/2),\qquad
\widehat b_3=\frac{b_2^2}{b_1}-b_1 .
\]

Indeed, with \(x=\pi r/L\) the double-angle identity gives \(q=2\cos x\). Positivity gives \(b_1>0\), and cosine is one-to-one on the interior of this interval. The triple-angle identity yields \(\sin(3x)/\sin x=4\cos^2x-1\). Reading from the opposite endpoint replaces \(x\) by \(\pi-x\), which keeps the first and third coefficients and reverses the second in equally gain-corrected inward frames. A ratio interval \([q_-,q_+]\) within the physical domain gives the reversed bounds \([\arccos(q_+/2),\arccos(q_-/2)]/\pi\). [Lean proof, decoder, held reading and error bounds](../../../../../Lean/Geometry/RadialModeReadout.lean)

Two positive sources at different positions, sharing the same launch phase, give a discriminating control. If their first amplitudes are \(a,b>0\) and their second-to-first ratios are \(u,v\), then

\[
b_{3,\mathrm{observed}}-\widehat b_{3,\mathrm{single}}
=\frac{ab}{a+b}(u-v)^2>0 .
\]

The independent third measurement can therefore reject a fitted single-source position. These implications require the specified source and gain law. A pattern satisfying the algebraic identities can have another origin.

## What the instruments recorded

**Blinded wave control.** A local wave advanced on 24 intervals with fixed ends. Each receiver sampled its adjacent site at 48 times. Separate standing-wave preparations determined the signed detector gains. The decoder received anonymous click counts, used two left amplitudes to estimate each source position and predicted a third from fresh acquisitions. All eight single sources passed at both ends within simultaneous 99% bounds. The largest position error from the left was \(0.004564L\). The two independently inferred endpoint ranges summed to \(L\) within \(0.009421L\). Both two-source controls failed the held-third test at both ends. In one, the left detector measured \(+0.06143\) against a prediction of \(-0.03188\). [Experiment](radial_wave_experiment.py) · [Raw click counts, calibrations and blind results](radial_wave_experiment.json)

**Unchanged law on 80 observers.** The sharp reports select an eight-seam route between observers 7 and 64. Source 5 is one enrolled hop from 7 and seven from 64. Source 67 has the reverse arrangement. At fixed grants we ran opposite pulse words on the same native port and analyzer. Matched acquisitions gave signed click-probability contrasts of 0.24506 at 7 and 0.19003 at 64 for their respective one-hop bookings, with simultaneous 99% uncertainty of ±0.00239. The original single detector draw happened to be unchanged in both pairs. For each modulated source, its sharp report reached the seven-hop endpoint but its modulation left that endpoint’s complete material record unchanged. Every arm reproduced the full sphere’s sharp journal hash. These native readings test the same preparation at both endpoints. They do not supply three coherent radial coefficients there. [Native runs and endpoint readings](radial-acquisition.json)

**An added coherent instrument on the same route.** We isolated the nine sites on the measured route, advanced an excitation with the hopping generator \(H=3I-A_{\rm path}\) and supplied a shared dwell and phase-sensitive endpoint readers. Local calibration pulses measured the gains. The walls of this instrument lie one site beyond the receivers, so the estimate subtracts that offset to report range from the receiving observer. The third reading was held out on a disjoint time grid. Results are in seam units of the added path.

| Source | Receiver | Measured range | Held path length | Third amplitude predicted | Third amplitude measured |
|---|---|---:|---:|---:|---:|
| 5 | 7 | 1.016 | 1 | 0.09462 | 0.09551 |
| 5 | 64 | 7.025 | 7 | 0.09661 | 0.09554 |
| 67 | 7 | 7.008 | 7 | 0.12213 | 0.12143 |
| 67 | 64 | 0.968 | 1 | 0.12345 | 0.12154 |

All four ranges cover the corresponding path length at the declared joint 99% precision. The two receivers’ ranges sum to 8.041 and 7.977 for the respective sources, compared with an eight-seam baseline. Cutting the middle link gave a null distant readout within detector uncertainty. Off-path observer 1 recorded a maximum absolute signed contrast of 0.00353 on the isolated guide, within the simultaneous null allowance of 0.00477. Opening all enrolled side seams raised that observer’s contrast to 0.13417 and increased endpoint held trace RMS errors from roughly 0.001 to 0.039–0.073 under the isolated-path spectral model. Selecting a one-dimensional guide was a substantive experimental assumption. [Apparatus, controls and reproduction](radial_acquisition.py) · [Uncertainty intervals and predictions](radial-acquisition.json)

**Native timing false positive.** Observer 0 on the Level 202 slice received 163 positive-load origins through slot zero in versions 1–16. The change in each retained load is one impulse at its first receipt. Its three sine projections satisfy the held-third identity to numerical precision. The corresponding three complex magnitudes all equal the original load. Moving the analysis epoch back by one version changes the apparent fractional position of every source by \(1/18\), with every native measurement fixed. Computing three projections of that single impulse cannot establish three independently acquired spatial field amplitudes. [Timing test](radial_timing_alias.py) · [Native receipts and numerical errors](radial-timing-alias.json)

## Scope and reproduction

The radial inference is proved for the stated field response, including the treatment of an unknown source brightness. The wave control and the added guide each instantiate it on their declared instruments. Applying it to an unmodified v3 observer would require a native source change that yields independently calibrated, phase-sensitive readings across more than one range in the same measured direction. The one-hop material response and the expanding sharp catalogue establish different parts of that requirement on the tested sphere.

Run from the RER repository root. The acquisition script can reconstruct its pinned native calibration table locally, or accept an existing copy through `--tables`.

```sh
(cd Lean && lake build Geometry.ObserverReceiptShells Geometry.RadialModeReadout)
python3 -B -m model.candidate_laws.reciprocal_seam.v3.spacetime.radial_wave_experiment --verify
python3 -B -m model.candidate_laws.reciprocal_seam.v3.spacetime.radial_acquisition --verify
python3 -B -m model.candidate_laws.reciprocal_seam.v3.spacetime.radial_timing_alias --verify
```
