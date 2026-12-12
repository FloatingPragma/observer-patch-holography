# Do the brighter and fainter pulse marks order two returns correctly?

[Two turns](../../../../../horizon_response/normalization/pulse/turn/TWICE.md) would fix central clock ratios on the physical optical correspondence. [Two timed relays](../../../../../horizon_response/normalization/pulse/turn/README.md#the-clock-test-and-the-missing-scale) give equal counts where that interpretation requires a ratio near 81. The full relay cannot supply the light time.

**The stronger pulse gives the earlier return.** At the sending end of
catalogue event 30004791520251 the two receiver comparisons first
change the returned mean at free field counts 4 and 6. The two phase
marks with unit gain order the radii the other way round. No increasing
map of these first signal magnitudes to a radial coordinate can fix
the order under the clock and light assumptions below.

[Design](DESIGN.md) · [Replay](read.py) · [Responses](record.json)
· [Controls](test_reply.py) · [Exposure marks](../transfer/ground/step/README.md)

## Ask for a reply

Use the [two calibrated measurements](../transfer/ground/scale/README.md)
on the closed 27-face aperture in Level 202 run `level202-r3000`,
release `20261203-electric-seams-v1`, manifest SHA-256
`4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
Use the shot-zero openings and change only the transfer at 71.
The light tests, routes and all feedback are calculated follow-ups.

1. Sender 1597173417 compares with 1597173422 on 71. Use separate
   preparations for contact 51 at count 2 and contact 1 at count 3.
   These are the first changes for the specified incident voltages.
   The receiver is the pair using that contact, choosing from its
   own quarter-turn detector outcome alone. In particular the peer
   on 1 cannot use an early indication on 52 to answer instead.
2. Pause free propagation for the booked operations. Make the same
   terminal comparison on every arm and record whether W arrived at
   the smaller endpoint. On the reply arm, **only on a hit**, exchange
   W and the colour back across that same contact. On the control
   park them. Keep all stocks in their resulting positions, keep
   misses, and resume free propagation with no further matter drive.
   This extra booking and resumption go beyond the archived schedule.
3. Measure 71 after each chosen number of free steps on fresh copies.
   For each launch subtract the control mean from the reply mean.
   Then subtract the result with 71 quiet from the result with 71
   active. The sender can do this without receiving the individual
   hit records through another channel.

## Why the background does not produce an earlier signal

All electric signs here use smaller to larger address. The active
launch is −3. In each hit branch a −3 stock at the smaller end is
replaced by a +1 stock. The [registered exchange](../../../../../../../electric.py)
adds four charge thirds to that link. On a fixed charge order it
translates the electric coordinate and leaves the magnetic coordinate
unchanged. Its inverse change in material charge at the other end
balances the shift. The paired preparations agree all the way through
the readout. Any field reaction to that readout, including a magnetic
change correlated with the hit, is common to the reply and control.
Linear evolution therefore sends a difference of four times the
unconditional hit probability from that link.

Let Hₖ carry a pure electric addition to the electric reading k
free advances later. On this chart with all faces hexagonal, put
G = CCᵀ/9 for signed incidence C. Then H₀ = I, H₁ = I−G and
Hₖ₊₁ = (2I−G)Hₖ − Hₖ₋₁. Each is a symmetric polynomial in G.
The first return coefficient back to 71 must equal the first
outgoing coefficient to the receiver link j. Thus for first age n
and first change d, Hₙ[71,j] = −d/3, and all earlier coefficients
are zero. The reader verifies the two directions by separate
integer updates.

With the [declared ground](../transfer/ground/README.md) the blank
has zero mean on the chosen links at the two stops. The difference
of hit probabilities is Δp = visibility times sin(2d/27)/6. The
first returned contrast is 4 Hₙ[71,j] Δp.

| Receiver | First d | Δp | First return at 71 | Free count |
| --- | ---: | ---: | ---: | ---: |
| 51, Near | −1/27 | −0.000452120 | −0.0000223269 | 4 |
| 1, Far | +1/243 | +0.0000502283 | −0.000000275601 | 6 |

The opposite sender endpoint records the opposite changes.
The tests vary both initial fields independently across the hit and
miss branches while keeping the two feedback arms matched. For mean
errors at most 2 × 10⁻⁸ in each of the four readings the resulting
intervals separate even the weaker signal from zero including errors
on a null comparison. This is a sensitivity requirement. No such
mean precision is claimed for the release. Waiting two extra free
advances before sending the Near reply moves its first return to 6.

## Which interpretation fails?

Suppose the sender is the regular static centre, each arm is a
prompt radial light return from one specified stationary mark and
the two records order the true round trips after accounting for
all apparatus delays. Only the order on the **one sending clock**
is needed. On the de Sitter branch a positive fractional radius x
has round trip cT = 2R atanh x, strictly increasing in x. This
would require the Near mark to be **smaller** than the Far mark.

If x increases with the measured first voltage magnitude, Near
must instead be larger. In particular, the [unit-gain home
comparison](../transfer/ground/step/README.md) gives x about
9.41 × 10⁻⁷ at Near and 1.16 × 10⁻⁸ at Far. The two measured
magnitudes differ by 8/243, well outside the phase errors. The
supplied gain giving x = 1/3 at both exact input values predicts
coincident returns instead. That last comparison concerns the exact
gain and inputs. A finite error in either recovered mark can split
the equality.

These conclusions test the joint assignment. The two free counts
exclude the time of the bookings, the release is shared by design,
the detector is commissioned to respond, and a closed field chart
need not carry physical radial rays. Assigning observer 0's later
colour comparison to the position of either receiver relative to
the source is an additional hypothesis. The controls exhibit an
explicit timing ambiguity. The comparison neither rules out a
physical horizon nor calibrates its proper area.

From the research repository root run the following. The first
command accepts `--mounted` followed by the observations directory
to check the catalogue and enrolled sites.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_28.record_ball.recovery.vacuum.ray.reply
d=$(printf %s "$m" | tr . /)
.venv/bin/python -B -m "$m.read" | diff - "$d/record.json"
.venv/bin/python -B -m pytest -q -W error -o consider_namespace_packages=true -p no:cacheprovider "$d"
~~~
