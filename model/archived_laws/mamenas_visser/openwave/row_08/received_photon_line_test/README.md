# Test the received OW-08 product for two modes at one frequency

The [matched wire](../matched_clock_wire/README.md) delivers the same
positive-energy neutral product that leaves the source after charge
recombination. This test compares all four dispatched one-hot lines
at each fixed pickup against the recorded cold receivers on a single
common clock. The wire, source and reference preparations are those of
the controlled OW-08 experiment.

The replay bins all 4,973,097 completed charged-source arrivals from the
two stored simulated laboratories and three federation levels. Each
line appears at each enrolled pickup. The native observer-time
generator and the matching wire's full-register action identify the
four cold-to-arrival phase rates as $b,2b,a,2a$, with
$a/b=(3+\sqrt{5})/2$. The independent hand calibration gives rates in
simultaneous 99% intervals [0.99578, 1.00401], [1.99156, 2.00802],
[2.61026, 2.62621] and [5.22052, 5.25242] per common-hand radian,
rounded outward. [Time and hand calibration](../observer_time/README.md) · [Joined counts and intervals](receipt.json)

The replay rederives the two single-step clock enclosures from the original
Ramsey counts. Full clock regeneration reproduces the numerical record.
Its historical specification checksum predates the added cosmological
carrier section.

The [finite comparison](ColdReferenceLines.lean) proves that
$0<b$ and $2b<a$ give one cold-to-arrival line per positive frequency in
this set. Each dispatched line is a single resolved receiver ray.
Within one triplet, the two adjacent-rung coherences have equal
increments and start from different levels. The positive frequency
measured from the cold host has multiplicity one at each pickup.
Pooling pickups counts spatial copies. This excludes a pair of
independent equal-frequency polarizations among the four cold-receiver
lines on the established clock. A different collective receiver mode
would require an independently established clock and source transfer.

Replay from the RER root.

```sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_08.received_photon_line_test
(cd Lean && lake env lean -j1 -DwarningAsError=true ../model/candidate_laws/mamenas_visser/openwave/row_08/received_photon_line_test/ColdReferenceLines.lean)
```
