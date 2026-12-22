# Interval Echo strict settling on a level-202 slice

The experiment records twelve initial loads per owner, the round and signed contrast of each completed repair, and the two endpoints of every shared repair. From these records either endpoint can recover its load at a given cut. The cuts count controller rounds. A material elapsed-time claim requires its own clock comparison. [Interval Echo law](../../../candidate_laws/interval_echo/SPEC.md) · [Strict native write and readiness check](../asynchronous.py)

## Construction and exact reduction

Use the certified level-202 address and gateway tables of the radius-2,582 Mamenas–Visser cut as fixed carrier data. Keep its 10,003,960 reported owners and use one more ring for Interval Echo's strict service. The preparation, offer stream, and readout are those of the sharp Interval Echo experiment. The carrier choice fixes the gateway ports throughout this comparison. [Carrier receipt](../../../candidate_laws/mamenas_visser/openwave/row_11/large_slice/aws_1000_sweep_run.json)

Prepare each port at load zero or two using the `oph.strict.wide.v1` address-keyed seed 20261126. An initially blank seam is ready when its endpoints have opposite extreme loads. An accepted write makes both endpoints read one and records the old signed contrast. A seam receives a quarter-probability offer when it has first priority at both endpoints among all ready seams. Gateways have first priority and are disjoint on ports. Internal priorities follow the registered cell seam order. The native write and readiness comparison realize these sharp transitions, including on doubled loads. [Independent native-column check](../asynchronous.py) · [Round-by-round reference](../../../candidate_laws/interval_echo/openwave/row_28_acceleration/experiment.py)

No ready seam is created by a write, since consumed ports remain at one. An initially ready gateway reserves both endpoints until its first accepted offer. Its history depends only on those initial endpoints and the common address-keyed offer stream. This makes one carrier ring sufficient at every cutoff for this service. For internal seams, process registered priorities in order. A candidate sharing a port with an earlier write disappears at the first such write. Otherwise it may first accept one round after the last higher-priority incident ready seam disappears. Induction over the internal priorities gives the same writes and rounds as the synchronous process. Quiet rounds follow from this implication. [Compiled event-time executor](kernel.cpp) · [Independent round oracle](./__init__.py)

The verifier compares the archived records at both ends of every shared gateway in the core, checks opposite initial loads and reciprocal internal writes, counts terminal ready seams, and repeats the round-by-round comparison at the center and a sample across the cut. The reported last write and terminal ready-seam checks concern the core and its incident gateways on this carrier.

## Settlement and archive

Observers recorded **44,826,134** completed repairs in or incident to the
**10,003,960** reported owners. The last write occurred at **round 81**.
A terminal census found zero ready seams in the core and at its gateways.
The strict service therefore predicts the same local loads through round
1,000. The archive reached private S3 74 seconds after EC2 launch. The
authenticated range reader reproduced all 1,001 center cuts and both signed
central gateway repairs. [Run receipt](results.json)


`complete.json` lists the uploaded objects, sizes and S3 checksums. `archive.sha256` verifies bulk downloads. `full.run.json` records the construction, counts, digests and observed settlement. `center.records.json` gives the center's full decoded history. `full.records.npz` uses stored arrays so an authorized S3 reader can fetch only the address and record ranges it needs. `full.topology.npz` preserves the verified carrier input.

From the RER checkout, use Python with NumPy, SciPy and `boto3`.

```sh
export AWS_DEFAULT_REGION=us-east-1
RUN='s3://oph-lss202-484819296236-us-east-1/runs/20261130-interval-echo-10m-1000sweep-e4d9a8'
aws s3 cp "$RUN/complete.json" -
aws s3 cp "$RUN/center.records.json" ./center.records.json
python3 -m model.experiments.interval_echo_consensus.lss202 query \
  "$RUN/full.records.npz" --sweep 1 --sweep 100 --sweep 500 --sweep 1000
```

With no `--owner` the query selects the center. Another query may supply the full decimal address of any reported owner. Sweep 0 gives the initial preparation.

The completed archive's source bundle is listed in `complete.json`. Use it
to run the same reader from an extracted copy of the verified source.
