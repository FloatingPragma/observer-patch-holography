# 2b · Can Chime II's first field returns be static light?

**The measured first returns fail one geometric prediction independently of the horizon radius.** Four receivers exchange signed pulses of the corner field in both directions. Five pairs return in two counts. Those five times put an upper limit of about 3.464 counts on the sixth return if these counts directly measure light on stationary paths in a de Sitter static patch. The sixth pair returns in four counts at every tested level.

These are [simulated continuations](static.py) from actual preparation records. The pulse uses the local field dynamics. It travels separately from the messages carrying the journals. The result tests a particular use of the first resolvable response. The continuum interior light signal and its physical clocks require a separate identification.

## The same four recipients throughout

Choose home 0 with corners A, B, C. Its neighbour across AB has fourth corner D. Assign A to home 0, B to that neighbour, C to the home across BC and D to the home across AD. Each home reads its assigned corner and the same three gateway reports used to set its clock. The homes and corners in each row are in ABCD order.

| Level | Home addresses | Corner addresses | Load seed | Meter seed |
| ---: | --- | --- | ---: | ---: |
| 0 | 0, 4, 6, 3 | 0, 11, 5, 10 | 1801 | 200 |
| 1 | 0, 16, 3, 12 | 0, 16, 13, 15 | 1802 | 201 |
| 2 | 0, 64, 3, 48 | 0, 46, 43, 45 | 1803 | 202 |
| 3 | 0, 256, 3, 192 | 0, 166, 163, 165 | 1804 | 203 |

Take the [recorded edge and rate answers](records/) at the end of the monitored preparation, before the original early probe. Use the [conditional Gaussian calculation](MIXED.md), including the common coordinate for local probes and marginalizing over the initial occupation ticket. The simulator samples fresh copies of this conditional distribution. The receiver decodes their noisy local readings. The original terminal probes have no role in the continuation. The same preparation record supports different replica settings, with no claim that the same quantum system underwent all of them.

## Signal and control

Run all twelve directed routes with independent meter noise. A sender applies +4096 or −4096 units of momentum at its corner and marks its local count. Every release round uses the same two half kicks and drift as Chime II. After each of four rounds the two homes read momentum, with independent Gaussian imprecision and position recoil of variance 1/2. Local acknowledged counts date these reports. The contact protocol supplies the synchronization and there is no conversion to laboratory time.

Each route has five groups of sixteen trials.

1. No pulse. This sets a mean receiving trace.
2. Positive pulse with the relay silent. This sets the sender's own mean trace.
3. Negative pulse with the relay silent. This supplies the other sender trace.
4. An independent random sign with no reply. This tests for false returns.
5. An independent random sign with the relay active. At the first absolute departure over 22 from the no-pulse mean, the relay launches 4096 units with the sign it read. It responds on the same marked count, with no added waiting round. The sender counts the first absolute departure over 22 from its own sign-matched silent trace.

All 768 active trials across the four levels report the correct sign at both ends. The measured outbound interval is exactly half the return interval in all cases. There are zero false returns in the 768 silent test trials. These are finite samples with shared calibrations. The probability of a false alarm with Gaussian noise is positive.

The first response has a separate analytic check. Write K for the weighted difference Gram matrix and h = 1/3. Over one release step an added momentum propagates to momentum by M = I − h²K/2. Over two steps it propagates by 2M² − I. These formulas follow by multiplying the two kicks and drift. The readout recoils have zero mean. For adjacent corners the first coefficient is at least h²/2. At the opposite corner the first coefficient vanishes and the second is h⁴(K²)₍CD₎/2, at least h⁴ since A and B each provide a path. Thus a direct launch supplies at least 227 units on the adjacent first response and 50 units on the opposite second response. The same calculation applies to the reply after subtracting the sender trace. This explains why the chosen detector resolves the earliest supported arrival. The large external pulses, real oscillator range and live relay are additional apparatus. The finite dispersion budget covers a different probe protocol.

## A withheld return

[Clocks and echoes in the spacetime paper](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex) divide each static round-trip time by twice the sending clock rate relative to the centre. Up to one common choice of unit this gives an optical distance. The optical metric of a static de Sitter patch is hyperbolic. For a direct signal the resulting distances must obey

$$
 d_{AB}^2+d_{CD}^2 \le
 d_{AC}^2+d_{AD}^2+d_{BC}^2+d_{BD}^2 .
$$

Indeed let M be the midpoint of AB. Nonpositive curvature bounds the squared distance from C to M by half the sum of the squared distances CA and CB less a quarter of AB squared. Apply the same bound to D. The triangle inequality gives CD² ≤ 2(CM² + DM²). Combining gives the displayed inequality, including the Euclidean limit.

In common release-count units the five measured half returns other than CD equal one. Hence CD ≤ √3. The measured CD is two. The left side exceeds the right by one. Changing the overall clock scale cannot repair the inequality. A common additive delay subtracted from each distance also fails. For delay b between zero and one the excess becomes 1 + 2b − 2b².

For an error of at most e in each distance, the smallest possible excess for e below one is (1−e)² + (2−e)² − 4(1+e)². Even the necessary inequality requires e ≥ (√204−14)/4, about 0.071. The clock resolution matters. Interpreting an arrival as somewhere within an entire sampled interval allows errors larger than this threshold. This test excludes an exact reading in the counted events. It leaves open a sub-count reconstruction and light carried by smoother wave packets.

## Independent spin readings and clock calibration

Each home prepares fresh [spin monitors](../chime/CLOCK.md) from its last three signed gateway answers. Use 262,144 independent trials per Cartesian direction to set the radial question. Estimate each local tick rate from a separate 65,536-couple word. Calibrate an unpolarized reference with its own word. During the return tests each sender starts empty tallies at launch and counts the observed ticks in 2,048 couples per acknowledged round through the arrival. The coupling of couples to rounds is supplied. These are independent noisy readings conditional on the gateways and agreed marks. The coupling itself cannot verify which clock runs at the physical rate.

Divide the accumulated ticks by the independently measured rate per couple and by twice 2,048. Average each directed distance over the 16 trials and symmetrize reciprocal pairs. The table gives the excess of the left side over the right for this clock. The clock error is the largest observed change of a directed distance from the common release counts. The two pointer columns use the original momentum units.

| Level | Largest silent residual | Weakest active return | Clock error | Excess on spin clocks | Held likelihood misses |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 6.87 | 67.25 | 0.0104 | 1.015 | 4 of 5 |
| 1 | 7.50 | 51.00 | 0.0102 | 0.964 | 5 of 5 |
| 2 | 6.49 | 49.90 | 0.0138 | 1.044 | 5 of 5 |
| 3 | 6.82 | 51.57 | 0.0180 | 0.959 | 4 of 5 |

A separate interpretation makes the **spin preparations themselves** the stationary locations. Measure their optical distances by fresh sign frequencies at the two likelihood extrema from tomography. Set one scale per sphere on AB. Use all other field returns to predict those five likelihood distances in the same units. The last column counts differences over three propagated marginal standard errors, using the [sign reader](../chime/clock.py) and the AB uncertainty. The comparisons share a calibration. At level 3, AB reads 0.7343 while BC reads 1.2673 at the same field return time. These preparations also fail to supply the proposed common optical ruler.

## Replay

From the repository root run `python -m model.candidate_laws.chime_v2.static` to regenerate the [four archives](static_data/) with seeds 489819 through 489822. Calling `static.audit(level)` uses the stored answers, checks the preparing tape digest and signed gateway settings, and decodes the returns. The path array indexes ordered pairs in lexicographic ABCD order, then trial group, repetition, count and endpoint, sender first. The calibration words contain four bits per couple. Each launch word uses the high four bits of each byte in the order of the two sign answers and two tally bits. No optical coordinate enters the propagation or the threshold.
