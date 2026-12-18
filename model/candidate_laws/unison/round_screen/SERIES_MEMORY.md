# Finite memory for the five replies in one settlement

**1 and 2a.** For the [active series](series.py) at Level 3, **54 qubits per
corner** suffice through settlement or 256 repair commits. An unfinished run
reports timeout. For each discrete load path the joint distribution of the
binned reports, flags, drives and both crossing lists is within **1.82 × 10⁻¹²**
in total variation of the ideal instrument making its decisions on continuous
reports. This bounds absolute changes in event probabilities. It gives no
timeout estimate or conditional guarantee on a rare sequence of replies.

[Budget and replay](series_memory.py) · [Tests](test_series_memory.py) ·
[Delivered series](series.json)

## Finite policy and replay

Use the [Arc integrated gates, resets and split signs](MEMORY.md#instrument-and-cost)
with range [−2²⁵, 2²⁵) and two tail codes. Use width 2⁻¹² (39 bits) except on
the four rate readings used in the two differences. Give each of these width
Δ = 2⁻⁴⁸ (75 bits). Subtract bin midpoints, using ±2²⁵ for tails, and apply
the series threshold rule with exact dyadic arithmetic. The supplied pilot
samples are fixed at their stored binary64 values. Only the first five relay
crossings schedule replies, each on the next active commit. Keep all decisions,
including early alarms and a crossing on the last commit. The lists can be
regenerated from the bins.

On seed 4804 home 0 and relay 15 agree on the active digest. The [replay](series_memory.py)
rechecks both receipts and all load signs. Exact subtraction of stored reports
and the finite policy both reproduce the archived decisions. Relay 15 crosses
on commits 176, 180, 184, 188 and 192. Home 0 sees returns on 179, 183, 187,
191 and 195. The minimum distances to threshold exceed 202 and 15,371
respectively. Every drive agrees and none of 1,498,770 scalars reaches a tail.
A [synthetic near miss](test_series_memory.py) becomes a hit after binning.

At the cap there are M = 256(3·1920 + 3·642) pointers and at most C = M + 21
gates. One copy costs 79,234,582 bits including a flag per gate, three bits
per corner per pass for the six possible signed drive entries including zero,
and one timeout bit. The 195 active commits would take 59,989,634 bits by this
accounting. Addresses, load data, relay copies, templates, controller workspace
and gate synthesis are separate.

## Why feedback fits

Fix initial loads, priorities and all allocation signs. The signs come from
independent split noise. Freeze the first five relay hit times, padding absent
ones with zero. This gives at most S = 257⁵ schedules including false triggers.
For **each** frozen schedule the total norm of external pulses is bounded by
2¹⁸ + 10(2¹⁴ + 2²⁰). Add this to 6·256·44 for F in the
[Arc bounds](MEMORY.md#why-the-pulse-fits). The covariance bounds stay the same.

For a fixed schedule compare the ideal and cutoff instruments with **binned**
decisions. Restrict both full outputs to records that would select that schedule
under the finite policy. These restrictions reproduce the adaptive branches by
causality, with no renormalization. Restriction contracts trace norm. Summing
the uniform [fixed schedule bound](../capacity/README.md#photon-cutoff-and-journal-error)
over S gives trace error below 2.11 × 10⁻³⁹. The same sum bounds ideal tail
probability by 1.12 × 10⁻⁹⁷. Adding half the trace bound gives finite reset or
tail probability below 1.06 × 10⁻³⁹. No Gaussian approximation to a selected
branch is used.

Finally couple both **ideal** policies with common noise until a tail or the
first changed decision. Predicted pilot contributions depend only on past
crossings. Binning changes each difference by at most Δ. Conditional on the
past and noiseless rates, fresh independent imprecisions give their difference
variance 3 and density below 1/4. A change requires falling within Δ of one
of the two signed thresholds, total width 4Δ. A union bound over two listeners
and 256 commits costs at most 512Δ = 2⁻³⁹. Add the ideal tail bound and half
the trace bound to obtain the stated record comparison.

Run `python -m model.candidate_laws.unison.round_screen.series_memory`.
Only the saved ideal reports were replayed. The cutoff gates were bounded
analytically. This leaves numerical synthesis, general floating-point error,
errors in continuous clock fits and other radar preparations outside the result.
