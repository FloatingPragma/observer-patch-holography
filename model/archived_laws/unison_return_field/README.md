# Does the same comparison have a rest frequency on different spheres?

**Yes in the free return field.** The Spindle turn gives
0.328863 radians per echo tick. The Loom turn gives zero.
The frequency comes from the hand and a local comparison.
There is no choice of packet weight. This is a new wave
memory on the two repairs. The final law remains open.

The [charged version](current/README.md) keeps the measured local
coefficient when the wave drives the electric field. Its
closed returns rule out the free spatially constant pattern
on both fully compared test runs. A local coefficient and
a rest reading of a charged particle are different claims.

## 1 · Substrate

Initialize a [memory](wave.py) from the signed deviation of
each real opening load from one. At each ballot reflect the
five incoming values about their common mean. Exchange three
with the actual neighbours. The other two return to each
other with opposite phases. Use the existing relative turn
between the axial and transverse directions of the triplet.
Stop with the repair. These waves do not vote on settlement.

The [calculation](THEORY.md) explains why the rule gives a
common frequency. It also shows why the proposed continuum
clock comparison must fail. The construction uses a classical
wave and supplied linear detectors. No conserved two list
inventory from [Pressure](../unison_pressure/README.md)
enters the experiment.

## 2a · Observer measurements and effective quantum fields

Homes 0 and the last home each receive the settled history.
The field meter reports the real part of the mean to one
part per million. Use two staggered returns to neighbours
to calibrate each display. Transfer the origin by the beacon
of home 0 and check reciprocity. The [reader](read.py)
uses only signed meter readings and stamps for the inversion.
Reordering the rows and changing local display units leave
its answer unchanged. Unequal propagation delays could
change it. These clocks share a supplied service.

### What can home 0 read locally?

Use the first resolved triple of mean readings at home 0
and the middle reading of each of its neighbours. Solve
the second difference equation for the local return
coefficient. The table gives the implied frequency of the
constant mode in radians per echo tick. Bounds round
outwards. A separate direct measurement uses the first
resolved triple of the average over the sphere.

| Level | Booking | Local interval with Spindle | Whole sphere comparison |
| --- | --- | --- | --- |
| 1 | 62192 | 0.328858 to 0.328869 | Incomplete |
| 1 | 63192 | 0.328845 to 0.328883 | Agrees |
| 1 | 64192 | 0.328832 to 0.328894 | Agrees |
| 1 | 65192 | 0.328833 to 0.328898 | Agrees |
| 2 | 62193 | 0.328861 to 0.328870 | Incomplete |
| 2 | 63193 | 0.328853 to 0.328869 | Agrees |
| 2 | 64193 | 0.328777 to 0.328940 | Agrees |
| 2 | 65193 | 0.328855 to 0.328868 | Incomplete |

The original comparison requires all challenge returns.
It covers five of eight spheres. The local calculation on
the smaller neighbourhood is a subsequent analysis. It
keeps all eight, with 354 later checks at home 0. All the
Loom local intervals include zero. These are deterministic
rounding bounds on the stated meters.

### Which observations distinguish a propagating wave?

On the five complete Spindle deliveries the local calibration
accounts for all 68,320 later triples. Setting the free turn
to zero misses 68,312. Keeping just the once averaged response
and discarding the memory misses 68,318. These are successive
comparisons on the same histories.

Obtain the neighbour matrix from echoes of range one.
For each spectral component withhold every frame after
the first two. Propagate from those two readings with
the specified comparison. All 206,760 predictions for
nonconstant components are inside their error bounds.
The count includes both auxiliary clock probes and the
central signal. It includes quiet components that cannot
resolve a frequency. The large count does not give that
many independent preparations.

## 2b · Emergent consensus universe

### Can the rest clock be used for the other modes?

Two extra comparisons change the free turn by one sixty
fourth of a radian in opposite directions. Compare their
frequency separation on each nonconstant spatial mode with
their separation at rest. The two copies are supplied probes.
The finite comparison of squared angular frequencies fails
on 189 of 201 resolved Spindle comparisons. The law's
difference of cosines agrees in all 201. The first count
is 16 of 17 on each full Level 1 comparison and 70 of 75
and 71 of 75 on Level 2. Loom leaves the two signs tied.

The first exploratory calculation compared a finite split
with the ratio at its centre. The reported test instead
uses both measured endpoints in each prediction. No
derivative approximation enters the count. The modes
are defined by neighbour comparisons. There is no
measurement of a moving particle's proper time or
absolute energy here.

### Replay

Use Python 3.13, NumPy 2.3.5, SciPy, Node and the clean
[Collider checkout](https://github.com/muellerberndt/large-defect-collider/tree/5e1371f8276a9b01989c3dbc855c178da660f31d).
From the OPH root set LDC to that path and use fresh
output directories. The [replay](replay.py) runs the
Collider ternary service and the Python memory. A second
service recomputes the settlement in Python with the
conjugate returns compressed into one complex slot and
the outer exchanges in reverse order. The [manifest
hashes](manifests.json) refer to this build.

The pilot uses Level 0 bookings 60191 and 61191 and Level 1
bookings 60192 and 61192. None completes all ranging.
Booking 61191 settles at opening. The other three give
a local calibration. Receivers are home 0 and home 19,
79 or 319 on Levels 0, 1 or 2 respectively.

```sh
m=model.candidate_laws.unison_return_field
for p in pilot live
do
  python -m "$m.wave" "$p" "free-$p" "$LDC"
  python -m "$m.read" "$p" "free-$p"
done
```
