# A named Level 13 wait test

**The commissioned hands distinguish when the reflector waits, but the
tagged network returns are not a stationary prompt-light ruler.** On
`20261203-electric-seams-v1`, observer 0 and enrolled neighbour 67108864
identify the same two marks going each way. They also identify a request,
its receipt at the neighbour, and the corresponding return. Local event
versions label the records. Only separate sampled spectral hands give
an elapsed comparison, in booked exposure units.
[Manifest, native receipt matches and qualified paths](level13_echo/NATIVE_ECHO.md)

## Compare exactly the same markers

The native archive supplies the enrolled links and the first reads.
Labels and hands are added instruments. No native electronic light pulse
was fired in this trial. Observer 0 has no original terminal hand and
the neighbour's terminal hand is booked with a third observer.
For each added hand, port-zero quadrature counts track two independently
resolved spectral gaps of the local exchange chip. Give the two hands
different initial phases. Decode elapsed intervals without the exposure
schedule and without synchronizing the remote clock. The stated
intervals carry simultaneous 99% coverage conditional on the stipulated
independent replica count model and the hand's unaliased branch.
[Hand acquisition and reducer](level13_hands.py) · [Raw counts and IDs](level13-hands.json)

| Comparison | Observer readout in exposure units |
| --- | --- |
| Immediate reply on the booked seam | Central elapsed 0.3903–0.4079 |
| Same request, two extra local service events at the neighbour | Central elapsed 0.7909–0.8084, neighbour’s dwell 0.3922–0.4097 |
| Compare the paired outbound marks at each end | Source over receiver interval 0.9767–1.0203 |
| Double the neighbour hand's duty only | Same events and tag IDs, source over receiver interval 0.4916–0.5081 |

The no-launch arm generates no matching tag. Changing only the remote
clock duty nearly doubles its locally read dwell and leaves the central
delayed return in the same interval to resolution. That isolates an
instrument setting. In particular, the ratio of one on common duty is
not evidence of equal proper clock rates in the emergent geometry.

## Hold out a transverse route

At observer 0's first launch, compare both orders through neighbour
67108864 and station 3. They return to the *same* observer at different
events (versions 9 and 5). The decoded duration difference is
**0.7825–0.8175 exposure units**. No strictly increasing central clock
can turn the different return events into one event. At the held launch,
the two tours return together, but the earlier reverse duration does
not repeat. Merely seeing equal returns in that held arm would give
a false positive. The other transverse arm, through 268435456, is
reciprocal at both launches but its fastest crossings pass back
through observer 0 rather than straight between the two neighbours.

Observer 0 stops crediting new facts to station 3's gateway after
version 3 even though it stays enrolled. An apparatus control that lets
tags ride consultations without new facts makes the loops equal at both
launches without changing a native receipt. The data distinguish
this repair-routing effect from stationary prompt propagation. The
alternative policy does not certify light travel either.
[Both routes, censored arms and the policy control](level13_transverse/README.md)

**What was established.** Shared event matching, a deliberate wait,
and distinct clock installations are resolved. The stationary prompt
range interpretation fails on the tested credit-gated reader. No
proper transverse area, proper four-volume, geometric vacuum, or
Level 202 transfer follows. For the next qualification compare a signed
free field tag on the same region with the material-book marker and a
deliberate relay hold. Require the independent measurements of prompt
reciprocity, proper clock-rate transfer and transverse area before
using the volume formula. Compare raw reference signals and matched
subtractions separately.
[What qualifies as a vacuum reference](VACUUM.md)

```sh
p=model.candidate_laws.reciprocal_seam.openwave.row_28.volume_readout
python3 -B -O -W error -m "$p.level13_echo.native_echo" --verify
python3 -B -O -W error -m "$p.level13_transverse.replay" --verify
python3 -B -O -W error -m "$p.level13_hands" --verify
python3 -B -O -W error -m "$p.vacuum_records" --verify
```
