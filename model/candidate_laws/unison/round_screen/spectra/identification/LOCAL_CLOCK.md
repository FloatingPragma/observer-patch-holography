# Can one home recover a hidden wait on Unison Arc?

**Yes on these sixteen Level 3 settlements.** With 32 possible waits,
a home chose the exact number of active writes 11.81% of the time on
average. The published triangle forecast reached 3.03%. Comparing both
homes after delivery raised accuracy to 17.74%. These averages weight
each settlement equally and use the same fixed fit from L3-1804.

## The new Level 3 bookings

The [plan](LOCAL_CLOCK_PLAN.md) preceded the reader and new runs. The
[receipt](local_clock.json) retains all 16 bookings from 731001 through
731016. All settled and verified. None had fewer than 33 writes or just
one complete start. There were 4382 starts. Estimates condition on that
length requirement and on one shared fit. Overlapping windows are dependent.
The targets use pilot knowledge and are engineering comparisons.
They give no population error bars.

The first two rows subtract the strongest control separately on each
history, including chance and the published method. The last two test
the same paired prediction. Effects are percentage points. The range
drops each history in turn and keeps both homes together.

Question | Mean | Median | Wins | Mean range | Decision
---|---|---|---|---|---
2a · All 32 | 8.179 | 8.254 | 16/16 | 8.086 to 8.274 | Support
2a · Choices and truth 9 to 32 | 3.601 | 3.679 | 16/16 | 3.480 to 3.709 | Support
2b · Pair over better home | 5.306 | 5.334 | 16/16 | 5.123 to 5.559 | Support
2b · Pair over shifted match | 6.057 | 5.967 | 15/16 | 5.691 to 6.541 | Support

All three decisions survive every single omission. Against their own
strongest controls the first and last homes win 16 times each with
mean gains of 7.98 and 8.09 points. With restricted choices those
figures are 16 and 15 wins and 4.86 and 1.95 points.

### Pooled exact hits

Reader | All 32 | Restricted to 24
---|---|---
One home denominator | 140224 | 105168
Home 0 | 16424 | 11108
Home 1279 | 16478 | 7117
Sum of scores | 24737 | 13200
Shifted match | 15977 | 12104
Two home denominator | 280448 | 210336
Individual predictions | 32902 | 18225
Published triangle | 8655 | 9297
Rotate starts | 8223 | 8296
Cycle terminal corners | 6307 | 6324
Zero opening | 9305 | 9058
Learn terminal alone | 9432 | 9222

Keeping all 32 answers while scoring true waits 9 through 32 gives
12292/210336 individual hits and 11403/105168 paired hits. Restricting
the answer set changes the question. The per gap recall numerators are
in each full confusion matrix.

### Where the reader fails

On 731012 the shifted match wins 169 to 157 out of 992. With restricted
choices the last home gets 29 of 744 against 42 from terminal readings
alone. The restricted pair beats the shifted
match on only 11 of 16 histories. The planned pairing test uses
all 32 choices.

The largest single off diagonal counts across histories for the first
home, last home and pair are respectively 103 for 9 read as 32, 88 for
8 read as 1 and 95 for 15 read as 20. Reading 6 as 1 is a largest error
at the first home on 12 histories. Reading 8 as 1 recurs at the last
on six. The pair reads 26 as 21 among its largest errors on three.
The smallest fresh margin across learned rules and controls is about
2.58 times 10⁻⁷. No numerical bracket changes a hit count.

### Effects by booking

The four differences follow the decision table order in percentage points.
Multiply starts by 32 for the denominator per home and per pair.

Seed | Starts | First | Last | Pair | All | Long | Better | Shifted
---|---|---|---|---|---|---|---|---
731001 | 260 | 789 | 897 | 1200 | 6.76 | 1.97 | 3.64 | 6.20
731002 | 337 | 1464 | 1290 | 2066 | 9.38 | 5.09 | 5.58 | 6.83
731003 | 240 | 992 | 995 | 1614 | 9.58 | 5.42 | 8.06 | 8.53
731004 | 126 | 514 | 512 | 763 | 8.63 | 2.66 | 6.18 | 7.56
731005 | 675 | 2464 | 2398 | 3572 | 8.02 | 4.13 | 5.13 | 5.16
731006 | 381 | 1663 | 1410 | 2466 | 9.29 | 5.36 | 6.59 | 3.55
731007 | 113 | 391 | 399 | 599 | 6.97 | 2.47 | 5.53 | 5.64
731008 | 189 | 720 | 736 | 1162 | 8.47 | 3.64 | 7.04 | 6.35
731009 | 289 | 1058 | 982 | 1518 | 7.09 | 2.95 | 4.97 | 4.73
731010 | 362 | 1213 | 1208 | 1700 | 7.11 | 2.41 | 4.20 | 5.73
731011 | 148 | 491 | 596 | 735 | 8.03 | 2.55 | 2.93 | 5.05
731012 | 31 | 142 | 82 | 157 | 6.75 | 2.22 | 1.51 | -1.21
731013 | 303 | 1169 | 1257 | 1929 | 9.15 | 4.33 | 6.93 | 11.54
731014 | 191 | 731 | 781 | 1095 | 8.89 | 3.72 | 5.14 | 6.89
731015 | 529 | 1812 | 1975 | 2739 | 7.92 | 4.73 | 4.51 | 5.72
731016 | 208 | 811 | 960 | 1422 | 8.79 | 3.98 | 6.94 | 8.62

## 2a · What one home receives

The [published forecast](windows.py) discards contacts across the triangle
boundary. Its calibration uses the wider field and reconstructed flux.
Both readers decide from the same three opening rates, three closing pins,
three side closings and three terminal rates. The new reader learns only
from labelled pairs at that home. The comparison cannot identify why the
readers differ. The final law remains open.

The chart supplies addresses. [Packets](../../../observer.py) carry the face
and its three consecutive side slots. The [chart](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/chime/memory.py)
numbers each edge from smaller to larger corner, even on a face that visits
it backwards. We check that traversal and reorder slots without changing
their signs. The two faces have no common corner. The last delivery has
the same active commitment as the first. Both seals must verify before
we take any column. No other home enters the local fit or prediction.

For each of 32 gaps fit three terminal rates to nine opening values with
no intercept. Divide each opening column by its training root mean square.
Minimize mean squared residual plus 0.03 times squared coefficient norm.
Undo scaling. Add 0.03 times the average residual second moment to the
diagonal of the residual second moment matrix C. A trial with residual r
earns minus half of the sum of rᵀ C⁻¹ r and log det C. Smallest gap wins
ties. The terminal control uses zero prediction and its own training
second moments. It can exploit changing end variance. The zero opening
control keeps the original residual matrices.

All trials with 32 possible ends enter separately in shuffled order.
An independent augmented least squares fit and triangular whitening check
every candidate on all 32 ends of the first start in each test history.
Tolerance is 1e-8 absolute plus 1e-10 relative. The receipt gives lower
and upper hit counts when the leading margin falls inside that tolerance
on the two scores. Rows of each confusion matrix are true gaps. Columns
are decisions. Divide recall hits by starts and absolute error sums by
total decisions. The second row set starts both axes at 9.

## 2b · What the homes compare

After delivery the experimenter identifies matching trials. Each home
fixes its own scores before sharing 32 numbers. Add corresponding entries
with unit weights. Roll the second vector sequence by one true gap within
each start to break correspondence. The result requires supplied matches.
It establishes neither independent noise nor optimal combination. This
is retrospective. It supplies no conversion to seconds, proper time,
independent clocks or geometry. A miss limits this reader. Excluding
every reader would require a bound on conditional laws.

## Known evidence

The [plan](LOCAL_CLOCK_PLAN.md) discloses the external pilot and earlier
Python replica discrepancies. The pilot read its baseline from the table.
We reproduced the entire [table](windows.json) from authenticated original
reports, including exact, within one and shifted counts per gap. The
[archive receipt](local_clock_archive.json) keeps these histories separate
from Collider. Singles pool two decisions per pair.
The [Collider replays](local_clock_replay.json) reproduce all twelve active
commitments, both receipts per run and all nine test matrices per reader.
The smallest learned score margin including controls is about 1.41 times
10⁻⁷ on the known histories. No count needs a wider bracket.

Level | Published | First | Last | Sum of scores | Pairs
---|---|---|---|---|---
2 | 415 | 636 | 330 | 532 | 6272
3 | 949 | 2064 | 1899 | 3019 | 17824
4 | 7261 | 18895 | 18634 | 30512 | 135040

At Level 2 the restricted reader loses to rotated openings by 523 to
532 on 9408 decisions. At Level 4 the most frequent first home error
in each history reads 8 as 3, up to 308 times. Restricting choices changes
that repeated error to 14 read as 9, up to 330 times.

## Replay

From the repository root use CPython 3.12 with the root requirements.

**Reproducing the file hashes.** Collider writes compressed NumPy
archives. Check the compressor with
`node -p "process.version + ' ' + process.versions.zlib"`.
Node v24.22.3 with zlib `1.3.2.1-motley-285e94b` reproduced the
registered compression in our checks. The build of Node v25.8.1
linked to zlib 1.2.12 produced different file hashes for identical
arrays. Keep the original receipts and the strict file check.
When diagnosing a mismatch compare the active commitments, both
receivers' receipts and the arrays, then repeat with the matching
compressor.

Set ROOT to the [mounted release](README.md#replay) and LDC to a clean
Collider checkout. The two release digests are the releases array in
each receipt, spectra first and unforced second. Each archive run names
its unforced manifest SHA-256. The Collider receipt records file hashes
and both seals. Keep all logs and directories outside the checkout.

```bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
P=model/candidate_laws/unison/round_screen/spectra/identification
M=model.candidate_laws.unison.round_screen.spectra.identification
python -B -m pytest -q -W error -o consider_namespace_packages=true "$P/test_local_clock.py"
python -B -m "$M.verify_local_clock" --archive "$ROOT" --levels 2 3 4 --check "$P/local_clock_archive.json"
test "$(git -C "$LDC" rev-parse HEAD)" = 1510d6f5e11f963990f80451bf813f30eab4ccac
test -z "$(git -C "$LDC" status --porcelain --untracked-files=no)"
OUT=$(mktemp -d)
mkdir "$OUT/known" "$OUT/fresh"
replay() (
  level=$1
  seed=$2
  folder=$3/L$level-$seed
  test ! -e "$folder"
  node "$LDC/tools/arc.mjs" run "$level" "$seed" --pulse none --out "$folder"
  node "$LDC/tools/arc.mjs" verify "$folder"
  node "$LDC/tools/arc.mjs" deliver "$folder" --receiver 0 --receiver "$((20*4**level-1))"
)
for level in 3 2 4; do
  for base in 1801 2801 3801 41001; do
    seed=$((level+base))
    replay "$level" "$seed" "$OUT/known" > "$OUT/known/L$level-$seed.log" 2>&1
  done
done
for seed in {731001..731016}; do
  replay 3 "$seed" "$OUT/fresh" > "$OUT/fresh/L3-$seed.log" 2>&1
done
python -B -m "$M.verify_local_clock" --known "$OUT/known" --levels 2 3 4 --check "$P/local_clock_replay.json"
python -B -m "$M.verify_local_clock" --known "$OUT/known" --fresh "$OUT/fresh" --check "$P/local_clock.json"
```

Replace --check and its path with --write and a new path for exclusive
creation. Check mode rebuilds every entry. Integer, label and provenance
changes fail. Floating summaries allow the stated tolerance. A changed
compression library can also change file hashes. Investigate such a
difference before comparing scores. The offline unit tests need no tapes.
