# The Unison Arc spectrum

[Interactive atlas](https://universes.floatingpragma.ai/) · [Twenty matched pairs](https://floatingpragma.ai/experiments/lss202-data.html#data-arc) · [Pulse manifest](https://dovybzrnzxfo1.cloudfront.net/local-replays/unison-arc/20261218-spectra-v1/manifest.json) · [No-pulse manifest](https://dovybzrnzxfo1.cloudfront.net/local-replays/unison-arc/20261218-spectra-v1/unforced/manifest.json) · [Arc law](../law.py) · [Conditional scalar extension](../BULK.md)

**The measured impulse response is consistent with a size-dependent spectrum.** The five names in the atlas denote frequency groups. Their observation does not identify a stable particle. The conditional scalar describes two-point readings. Its use as a complete field theory of every observable would require separate higher-order tests.

## Which signals persist?

With an opening pulse, [25 of 26 eligible profiles persisted](PERSISTENCE.md). Without it, [38 of 41 screen forecasts passed](COHERENCE.md), close to the noisy model's expectation of 37.04. None of 34 angular combinations passed both the input forecasts and the amplitude and phase test. The paired simulations share load histories and random inputs.

[Forecast reader](coherence.py) · [Angular comparison](continuity.py) · [Tests](test_coherence.py) · [Fluctuation strengths](FLUCTUATION.md) · [Motion](PACKET.md) · [Geometry controls](MATCHED.md) · [Likelihood of the recorded reports](LIKELIHOOD.md)

The [no-pulse clock comparison](identification/README.md) learns a local response from one settlement per level. Two disjoint sets of 1,281 corners each recover all 1 to 32 write intervals in the three level 4 tests. The same reader at one home loses this accuracy. The duration in proper time remains open.

The [uniform restoring comparison](identification/RESTORING.md) measures both directions of the scalar response. Its inferred turn per hand radian is smaller at level 4 than at levels 2 and 3. The installed pin accounts for the result within the measured bounds.

## 1 · Settlement

The [AWS experiment](campaign.py) runs four seeds on each complete sphere from 20 to 5,120 homes. It uses the kernel at `ffcc2590b73eaf3fc0d8cb3f7b0852180a7b5357`. One momentum impulse of 2¹⁸ enters the first corner of home 0 during the first active pass. Loads and ballots are sampled. All attempts are retained. Settlement requires agreed absence of a vacancy or a double. Changing the allowed order of disjoint repairs is checked on every pass. Home 0 and the last home have distinct local arrival records and reconstruct the same active digest. This is a simulated instrument, with continuous meter sampling.

The four files for each run carry the initial loads and recorded pair operations in home.json, meter reports in pass.npz, local commitments, signs and seals in versions.npz, and observer projections and scores in result.json. [Verification](verify.py) checks digests and repeats delivery, consent, receipt and frequency tests. The top manifest SHA-256 is `a16924a79d171568b4d6d84876bbc6272068f22a7ab90d16cfe354e6851d75c8`. All 20 AWS deliveries replayed. Separate local runs matched the home files exactly. The Level 4 meter files differed by up to 5.69 × 10⁻¹⁴ in one reading. Recomputed digests therefore differ across machines at this level. Keep both receivers on the same preparation.

## 2a · Two detectors and a conditional 3+1D interpretation

[Delivery](../receive.py) collects packets at each receiver and checks overlapping copies and local seals. The spectral code receives the unpacked public columns. It reconstructs the specified round chart from the received triangles. It fits the first five zonal profiles of each rate and closing pin separately. All frequencies are fitted within the open Nyquist interval. The chart never selects a frequency window. Use the first 64 entries for 72 or more writes. Otherwise take the smaller of 64 and two thirds rounded down. Require 12 training and eight held entries. Seven of twenty histories were too short. The [line checks](lines.py) include positive weights, phase span, agreement of both detectors and prediction of the withheld waveforms.

Assume the [ordered quiet Gaussian comparison](../READINGS.md), isotropic response, Wick prescription and [regular latitude profiles](../LATITUDE.md). Then the spectral support for the value channel is a sum of two measured frequencies and for the derivative channel a sum of four. The conditional propagation uses the measured powers and angular products. For each component at the same direction and latitude 30° the equatorial coefficient is multiplied by its degree-dependent radial function squared. The [catalogue](catalogue.py) reports the weighted average per bulk degree from 0 to 4, discloses incomplete groups, and retains each component. This tests a conditional continuation. It is not an additional observation at depth. Unexcited angular directions, unresolved near-coincidences and changes of the ordering assumptions matter.

[Independent control](controls.py) discards stored frequencies, weights and chart radius. Of 65 paired time profiles, 58 pass the timing checks and none pass after the registered shuffle. They share preparations. Angular products can give several frequencies from one preparation without adding independent trials.

## 2b · Units and the observer

Assign one active observer write 5.391247 × 10⁻⁴⁴ s by convention, using [CODATA 2022](https://physics.nist.gov/cuu/pdf/JPCRD2022CODATA.pdf#page=45). Seals and delivery are excluded. The local reference frequency in hertz is angular frequency per write divided by 2π times the assigned duration, i.e. θ/(2πtₚ). Use hf in joules. The mass equivalent hf/c² in kg is distinct from any inferred rest mass. The de Sitter interpretation needs a gain and a clock. The same optical readings admit a static alternative. The supplied tick conversion alone cannot choose between them.

## Replay

From the theory repository root, with NumPy and SciPy installed, put the four downloaded files in a folder named L3-1804. The first example verifies that recording. The second generates a fresh settlement in a new folder. The full campaign is the list RUNS in campaign.py.

~~~sh
python3 -B -c 'from pathlib import Path; from model.candidate_laws.unison.round_screen.spectra.verify import check; print(check(Path("L3-1804"))[0]["receipts"])'
p=model.candidate_laws.unison.round_screen.spectra
python3 -B -m "$p.campaign" 3 1804 /tmp/arc-repeat
python3 -B -m pytest -q model/candidate_laws/unison/round_screen/spectra/
~~~

For all 20 downloads use `python3 -B -m "$p.verify" TAPES MANIFESTS VIEWS`. VIEWS stores only the geometry and settled loads recovered through delivery. For the site, name each copy of result.json by its run, for example L3-1804.json, under SUMMARIES, then run `python3 -B -m "$p.catalogue" AWS SUMMARIES VIEWS SITE`. The [unforced follow-up](quiet.py) uses the same initial seeds and no impulse.
