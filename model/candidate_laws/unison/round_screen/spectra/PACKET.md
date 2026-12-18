# Do bright regions keep moving after the fit ends?

**2a · Screen localization.** In four complete, unforced Level 3 Arc settlements, homes 0 and 1279 can identify patches with persistent excess signal. **None of the 26 selected paths continued to beat all the stationary and turning controls.** This tests one way of recognizing a moving excitation from the received reports. A stable particle, its charge and an identification in depth remain open.

[Reader](packet.py) · [Per-window paths, comparisons and receipts](packet.json) · [Tests](test_packet.py) · [No-launch acquisition](quiet.py)

## Preparation and detector

The two homes verify the same active history within each settlement through [delivery](../receive.py). Every external launch entry is zero. Ordinary load transfer, recoil and meter noise continue. A write is one active commitment at each source, matched by the journal protocol. The homes compare the completed histories after delivery. The prediction withholds later measurements but requires no online access to distant reports. Seal and forwarding counts add no measurement time.

Use the mid-rate p, closing pin z and incident closing seam differences d at a corner i. Following the [meter](../../candidate.py) and [pin](../law.py), define

    Pᵢ = pᵢ² − 3/2 + zᵢ² − 3 + ½ Σₑ incident to i (dₑ² − 3).

The offsets remove the expected additive imprecision at strength 1/3. The factor 1/2 splits an edge between its endpoints. These staggered squares are a signal-power proxy. Their sum has no conservation guarantee. Single readings can give negative estimates. Sum P over the centre and its immediate neighbours and divide by the [chart](../geometry.py) area of the same ring. Subtract the spatial mean at that write and divide by the spatial standard deviation across 642 centres. A constant frame receives zero. Scores measure contrast with other centres. They are neither likelihoods nor uncertainties on an energy reading.

## One prediction per complete window

Use consecutive disjoint windows of 32 active writes starting at the initial write. Keep the short remainders in the count. For each window use a bank of 46,224 trajectories. Start at each corner, try 24 equally spaced bearings from its lowest-numbered neighbour and advance on a great circle at 1/4, 1/2 or 3/4 of the supplied optical speed. This speed corresponds to √(3/2)/3 edge units per write. Use the nearest reported corner at each sample. The centre can jump a whole edge between samples even when its interpolated speed is subluminal.

Use only the opening 16 writes to select the path with the largest minimum among four consecutive four-write mean contrasts. Select a fixed centre by the same rule. Keep the first in bank order for ties. Freeze both choices, continue the motion for 16 new writes and require all three comparisons.

1. All eight four-write means are at least one spatial standard deviation above the mean.
2. The mean on the later 16 writes beats each of three alternatives. Stay at the last training position, stay at the separately selected fixed centre, or turn back at the first predicted position and retrace the path at the same speed.
3. Rank in the top ten among the actual mean and 999 fixed permutations of the 16 held frames along that path. Count ties against motion. The permutations preserve instantaneous spatial structure. Ordered noise, repair and overlapping patches invalidate an exchangeable-noise interpretation of this rank.

These are exploratory detection choices. Only one candidate per window advances to the held test. The independent variable is the matched active index. No spectrum, phase fit, mass, inferred latitude, elapsed SI duration or hidden field variable enters.

## Results

| Allocation | Writes | Windows | Unused end | Localized | Beats motion controls | Top ten shuffled rank |
|---|---:|---:|---:|---:|---:|---:|
| 1804 | 220 | 6 | 28 | 2 | 0 | 1 |
| 2804 | 98 | 3 | 2 | 1 | 0 | 0 |
| 3804 | 167 | 5 | 7 | 2 | 0 | 0 |
| 41004 | 388 | 12 | 4 | 2 | 0 | 0 |
| Total | 873 | 26 | 41 | 7 | 0 | 1 |

Across windows the training mean was 3.495. Continued motion averaged 1.184 on held writes, against 2.428 for the frozen endpoint, 3.258 for the fixed centre, 2.639 for reversal and 1.143 for shuffling. Continued motion beat these first three rivals individually in 1, 1 and 2 windows respectively. The slowest allowed motion won training in 25 windows.

An additional check after fitting placed 25 of 26 fixed centres at or beside a fivefold corner. These neighbourhoods contain 72 of 642 possible centres. Fixed geometry, ring areas, position-dependent fluctuations and variations in sensitivity remain possible explanations. A follow-up should estimate site-specific reference levels from separate quiet allocations and test unseen histories.

The tests include artificial reports with a bright rate at the successive positions of a known track. That example passes, and replacing the held motion with a stationary peak fails. The positive example checks sensitivity to one resolvable signal only. Some tracks share similar training footprints, a weak excitation can lose to a stationary patch and an excitation moving differently can leave the template. Neither this null nor a single positive track settles the question of stability.

## Replay

From the repository root, supply the folder containing the four unforced L3 allocation directories, each with home.json, pass.npz and versions.npz. The reader processes one allocation at a time. The trajectory index occupies about 5.6 MiB, and each fit samples 739,584 training scores. The first command rewrites packet.json. The second checks the saved summary and the synthetic detector controls.

~~~sh
python3 -B -m model.candidate_laws.unison.round_screen.spectra.packet /path/to/natural
python3 -B -m pytest -q -o consider_namespace_packages=true model/candidate_laws/unison/round_screen/spectra/test_packet.py
~~~
