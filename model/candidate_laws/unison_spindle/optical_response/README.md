# What can an observer infer from a changing field response?

**The delivered signals carry a change that an angular ruler
could read as growth. Its conversion to a physical volume
remains open.** Applying the same angular response, resting
clock rates and even a supplied radar delay to two regular
3+1D descriptions gives opposite volume changes. Both examples
focus radial light. A transverse measurement inside the wall
would distinguish them.

The [stronger construction](null_convergence/README.md) checks
every null direction. The [three-station comparison](../three_station/README.md)
tests a real return and asks which interiors can include the
moving source with its electric response.

## 1 · Where the measurements come from

Use the [pinned unpulsed Spindle settlements](../outside_survey/REPLAY.md),
176 L2 and four L3. No new simulations. Homes 0 and 319 or
0 and 1279 verify their receipts and compare the independently
unpacked active reports through consent. Match source labels
after delivery. Use the reference modular calibration
$\pi/(6\log 3)$ per active write. A write is local to each
origin. An average across origins at one label is an observer's
comparison rule. It supplies no physical simultaneity.

The random starts ran the whole repair law. Only original
answers count as measured. The [negative-direction test](NEGATIVE.md)
uses calculated weights. The [clock test](HANDS.md) rebuilds
the conditional sign probabilities. They use recorded settings
and transactions. The alternatives in the geometry tests
are mathematical constructions. Matching Loom bookings have
the same field inputs and different hand dynamics. These sign
tests concern Spindle. The final law remains open.

## 2a · Did the signal reach another detector?

* [Last transfers](IMPULSE.md) give 46,909 L2 and 8,098 L3
  launches without requiring their paths to stay put. A
  measurement using only the real loop reports predicts a
  pooled L2 response of 0.0795. The imaginary reports give
  0.0809 and the electric listeners outside both homes give
  0.0831. The electric result resolves the response on pooled
  L2 only. Neither earlier control does.
* [Magnetic stiffness](SECTOR.md) is the local derivative of
  the measured force in the assigned central direction. The
  two blocks give distinct normalized responses. On all four
  L3 histories the data resolve [negative elementary directions](NEGATIVE.md)
  and positive broad angular averages together.
* [Clocks](HANDS.md) test a change of elapsed time inferred
  from the same real reports. On 106,546 L2 and 9,381 L3
  readings the two direct assignments at fixed spatial scale
  fail on the pools. Keeping the reference turn works equally
  for a varying spatial scale and a medium.

## 2b · Which part could be geometry?

* [Eight angular directions](ANGULAR.md) give a weaker mean
  response late in every L3 history. A direct interpretation as
  inverse squared radius gives late to early ratios of 1.159 to
  1.331. Extending that conversion to the first opening fails
  a focusing test on all four. The directional structure also
  challenges an exactly round response.
* [Smooth angular functions](SKY.md) predict some withheld
  directional readings. In the final window the unmodified
  forecast from the first half fails on the second half in
  every L3 history. Even-to-odd prediction is more successful.
* [Two regular interiors](RADAR.md) separate growth of an
  angular ruler from growth of a volume. At an inner station
  on L3-1804, the same assumed delay would give a difference
  of 1.099 light-write units per radian between the proposed
  transverse rulers. The law has yet to identify an instrument
  that measures this separation at that delay.
* A proposed [relay](RELAY.md) would return within 97 writes
  in just one of the two geometries on L3-1804. No such
  return is identified in the archive.

The experiments test parts of an effective description. An
independent identification of radial stations, a response to
the same measured source at calibrated coupling and the full
[fixed-volume or null balance](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2767)
remain open. They cannot be inferred from angular fits or
one-direction focusing alone.

## Replay

Use the [archive paths, manifest hashes and platform notes](../outside_survey/REPLAY.md)
and the repository environment. Work from the repository root.
The first seven commands after the assignments reopen the
complete original deliveries. The next two readers calculate
conditional examples from the derived reports. The last reopens
the original L3 deliveries for a trigger check. Each command
replaces its own report. The tests work from a checkout.

~~~sh
m=model.candidate_laws.unison_spindle.optical_response
p=model/candidate_laws/unison_spindle/optical_response
python -m "$m.impulse" "$DATA" "$RUN" "$L3"
python -m "$m.sector" "$DATA" "$RUN" "$L3"
python -m "$m.negative" "$L3"
python -m "$m.hands" "$DATA" "$RUN" "$L3"
python -m "$m.angular" "$DATA" "$RUN" "$L3"
python -m "$m.sky" "$L3"
python -m "$m.sampling" "$DATA" "$RUN" "$L3"
python -m "$m.ball"
python -m "$m.radar"
python -m "$m.relay" "$L3"
python -m pytest -q "$p"
(cd Lean && lake env lean "../$p/Optical.lean")
~~~

[Plans](PLAN.md) · [Angular follow-up](ANGULAR_PLAN.md) · [Prediction split](SKY_PLAN.md)
· [Finite detector follow-up](SAMPLING.md) · [Finite algebra](Optical.lean)

The archive and the tests are exploratory. Each family reports
its own thresholds. The same cases and scores recur across
different questions. No pooled result is assigned to an
individual settlement. Lean checks the specified algebraic
steps. The instrument model, differential geometry, numerical
bounds and measurement custody have separate arguments.
