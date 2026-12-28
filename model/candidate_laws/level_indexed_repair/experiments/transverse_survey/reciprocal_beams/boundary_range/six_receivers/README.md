# How can a small triangle tell observers about a larger one?

Observers launch payments around a loop of six homes. Six other observers catch them. Where a payment lands gives the observers a way to distinguish its starting points. One pattern in their catch counts survives a second trip better than every other nonconstant pattern. In that pattern, **the triangle between 13, 47 and 51 has exactly three times the area of the triangle between 13 and its neighbours 4 and 26**. This is an area in the measured detector coordinates. The result also gives a local test for interpreting it as physical area. [Protocol](PLAN.md) · [Finite transfer theorem](Rim.lean) · [Source and area on one continuous history](clock_area/README.md)

## What the observers actually count

The six working homes, in order, are 13, 4, 15, 30, 47 and 26. Their outward contacts reach 24, 1, 28, 51, 70 and 45. In each trial a caller sends 40 inward pulses. A receiving working home pays the received surplus through its next ordinary door. The first outside receiver keeps the payment. The apparatus supplies the admissions, the shutters and the service permissions.

When 24 launches at 13, the six exterior receivers count **18, 7, 3, 2, 3 and 7**. Changing the caller rotates the list. All sixteen source placements on each of bounded Level 202 openings 1501 and 1502 give the same matrix. Launches directly at 13 and 47 confirm their corresponding rows. Holding 30 intercepts four or five of a 40-shot control depending on the preparation; the receiver at 51 then gets zero. [Raw journals](books.json.gz) · [Paired-ticket verifier](read_modes.py) · [Exact counts and controls](readings.json)

Dividing the counts by 40 gives the measured transfer matrix P. A detector contrast assigns weights to the six possible catches. If one traversal multiplies its mean by g at every input, g is its gain. The measured symmetric P has a constant response of gain 1. Its three nonconstant gains are ½, ¼ and ⅕, with respectively two, two and one independent contrasts. The verifier checks the four orthogonal projectors by exact arithmetic; their ranks exhaust the six possible outputs. This selection needs no input distances or angles.

Compare a launch at 13 or 47 by its vector of six landing frequencies. At terminal 51 a unit already there has the single outcome 51. Project these three vectors onto the specified contrasts, using the same weight for each detector. In the leading pair, the squared distances 13–47, 47–51 and 13–51 are **¼, ¼ and ¾**. The first two squared ranges therefore have ratio 1. Using the next pair on exactly the same receipts gives 1/7. The phase-insensitive terminal count instrument and the choice of observable both matter.

## The catchers can pay for the experiment again

On each of two openings and two source placements, 2,400 units launched at 13 or 47 were captured. Every catcher then spent its own earnings in complete three-door turns, one inward payment per three spent. No new loading or reset separated the passes. For 13 on opening 1502 placement 0 the first counts were 1,080, 420, 180, 120, 180 and 420. The six second counts were **222, 153, 97, 78, 97 and 153**, exactly the prediction from P. The first second-pass arrival at 51 was ticket (30, door 2, ordinal 725) at its credit 1854. [Native continuations](acquire_modes.py)

The leading pattern also has an interpretation that uses the entire histogram. Under exact complete-turn transfers, P raised to the k-th power multiplies each nonconstant contrast by its own gain raised to k. Relative to the ½ sector, the remaining amplitudes decrease at least as fast as (½)ᵏ. Compare the full landing distributions at a common pass, with the terminal outcome making one fewer traversal than an interior launch. Removing the common uniform component and rescaling all contrasts equally leaves the ½ sector in the large-pass limit. This is a limit of increasingly funded surveys. It makes no prediction of infinite measurements by a finite observer.

In ten additional histories the catchers used just the latest cohort’s earnings at every stage and parked indivisible change. From 2,400 initial units at 13 the successive cohorts contained 2,400, 800, 266, 87, 27 and 6. The full-histogram squared range ratio was about 0.337, 0.668, 0.880 and 0.969 on the first four passes, then 0.5 and zero. The first two match the complete-turn powers exactly. At the last comparison the local triangle collapsed in the detector coordinates. Equal weighting of named outcomes and sufficient exposure are part of this measurement. [All stage counts](stage-readings.json) · [Native spend-down](relaunch.py) · [Independent replay](read_stages.py)

## The finite implication for area

Consider a candidate local Cartesian description in any finite spatial dimension. Let xᵢ be the position assigned to each of the six working observers, and yᵢ that of its outward catcher. The index follows the measured ring. Two premises are enough:

1. Each xᵢ is the mean of its three neighbours’ readings in these coordinates: 3xᵢ=xᵢ₋₁+xᵢ₊₁+yᵢ.
2. The sum of the six squared outward lengths equals the sum of the six squared lengths around the ring. This is a single scalar measurement. Individual lengths can differ.

For one coordinate write the six values as a,b,c,d,e,f. After applying the first premise, the outward sum minus the ring sum equals

    [(a+d)−(b+e)]² + [(b+e)−(c+f)]² + [(c+f)−(a+d)]²
        + 2(a−b+c−d+e−f)².

Summing over coordinates preserves nonnegativity. Zero total forces each square to vanish. Relative to 13 let u point to 4 and v to 26. The displacements to 47 and to 51 then equal u+2v and 3u+3v. Their oriented double-area in every coordinate plane is −3 times that of u,v. The area relation survives any common linear change of physical scale or shear, including a degeneracy in which both areas vanish. A second exact prediction follows:

    d(13,47)² − d(47,51)² = 3 [d(13,26)² − d(13,4)²].

An independent near-arm comparison at 13 could therefore fix the distant squared-range difference without first measuring both distant ranges. The [Lean proof](Rim.lean) proves the contrast and the squared-area identity. A common local Euclidean description of the displacements and the two measured premises define its physical domain.

In the ½-gain detector coordinates these premises follow directly from the six measured rows; the scalar excess is zero. It is ¾ and 12/25 for the faster patterns. The source-weighted mean triangle area has zero slope on 1501 and 1502 even for the enrolled 8- and 20-shot prefixes. At those shorter exposures the full six mean-value equations fail on every measured arm. [Short-exposure controls](prefix.json) · [Flight reader](prefix.py)

The zero source response has a stronger explanation for this apparatus. At all six homes and all six catchers, the stocks, next doors, credit and debit counts, and directed ordinals at the end of source clearance coincide in the four groups 0–3, 4–7, 8–11 and 12–15. Each group has equal numbers of even- and odd-parity placements. Consequently any future instrument confined to these contacts, using only these mechanical readings and their new unmarked continuations with common external inputs and passive absorption outside, has zero slope under the parity reweighting. This follows by induction on payments and also covers adaptive choices based on those readings. Adding one earlier observer’s compact source book can give a slope up to ¼ on 1501, and zero on 1502. The earlier books at homes 0 and 2 together suffice with the ring readings on both. New paths through other homes can carry fresh information. [Exact partitions and extra-witness test](aperture.json) · [Verifier](aperture.py)

For gravity, the physical volume-work cancellation, stationarity, and identification of the entropy and the common face are separate premises. If the far triangle is that face, both geometric transfer premises hold throughout the variation, and η is constant, the [three-region implication](../../../../cut_variance/source_telemetry/held_work/source_amplitude/interface/README.md) at t=½ requires **η times the derivative of the near area to be −ln(3)/12**. Only the detector-coordinate premises have been established here. [Independent clock and speed bounds](../area_comparison/README.md) · [Thirty pair readings and a withheld detector distance](range_test/README.md)

Run `python3 -IB acquire_modes.py` and `python3 -IB relaunch.py` in the simulator environment. The receipt readers `read_modes.py`, `prefix.py`, `aperture.py` and `read_stages.py` run with `python3 -ISB`. Check `Rim.lean` in the repository’s Lean environment.
