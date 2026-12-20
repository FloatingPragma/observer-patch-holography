# Reproduce the Latch comparisons

From the repository root use the model environment and the Collider
checkout alongside the repository. The acquisition commands check
existing archives on the generating environment. The tests use
tolerances on derived floating point quantities.

~~~sh
p=model.candidate_laws.unison_latch
c=../large-defect-collider
python -m "$p.acquire" "$c" fit
python -m "$p.forecast"
python -m "$p.acquire" "$c" test
python -m "$p.score"
python -m "$p.loops" "$c"
python -m "$p.loop_read"
python -m "$p.chart"
for arm in draw axis
do
    python -m "$p.cone_runs" "$c" "$arm"
    python -m "$p.cone_read" "$arm"
done
python -m "$p.signal_mean"
python -m "$p.signal_runs" "$c"
python -m "$p.signal_read"
python -m "$p.duration"
python -m "$p.clock" freeze
python -m "$p.clock" "$c"
python -m "$p.clock" score
python -m pytest -q model/candidate_laws/unison_latch
cd Lean && lake env lean ../model/candidate_laws/unison_latch/Flat.lean
~~~

The [driver](acquire.py) executes the pinned Collider from initialization
on each sphere. It checks a second legal order, replays commitments,
compares the twenty deliveries and stores the common active journal
once. Each receiver retains a separate seal. Each receipt file binds
the corresponding archive and source files. The loader checks the
active signatures and receipt paths. Full reproduction of terminal
draws requires rerunning the law.

| Panel | Complete L0 spheres | Active writes | Records | Receipts |
| --- | ---: | ---: | --- | --- |
| Ordinary and controls | 96 | 408 | [fit](fit.npz) | [headers](fit.json.gz) |
| Pair measurements | 1,088 | 1,088 | [test](test.npz) | [headers](test.json.gz) |
| Loop costs | 24 | 48 | [loops](loops.npz) | [headers](loops.json.gz) |
| Outcome interventions | 94 | 1,023 | [draw](draw.npz) | [headers](draw.json.gz) |
| Setting interventions | 10 | 78 | [axis](axis.npz) | [headers](axis.json.gz) |
| Fresh signals | 384 | 1,082 | [signal](signal.npz) | [headers](signal.json.gz) |
| Triplet clock | 66 | 66 | [clock](clock.npz) | [headers](clock.json.gz) |

The [meter and pair forecast](forecast.py) fixes [the analysers](rays.npz).
The [local settings](cone_runs.py) and [outcome comparisons](cone_read.py)
use the initial Latch receipts. The [fresh runs](signal_runs.py)
test the [conditional means](signal_mean.json) on subsequent independent
offers. The [reader](signal_read.py) scores both named sites. The counts
include controlled repetitions, separate arms and initial consents.
A replay of one settlement adds no sample.
