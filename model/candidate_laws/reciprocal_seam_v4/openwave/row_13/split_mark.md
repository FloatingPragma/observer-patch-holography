# One end contact can tell that a split was recorded

The two holders at the right end, 1557806850 and 1557806862, compare the frequency of an odd exchange sign at their next scheduled contact. **It rises by over 12 percentage points on N and 13.8 on P when a pointer records the split answer.** Keep every attempt, including both answers. This is a local readout of a supplied collective operation. The end contact was selected after examining the nine links.

| Increase over a matched blank | N | P |
|---|---:|---:|
| Odd frequency at the right end | > .120 | > .138 |
| Next four visits, duration response D in radians | > .465 | > .389 |
| [Conserved mean F inferred separately](slot_floor.md#what-does-leaving-a-record-change) | > .109 | > .077 |

[Readings](split_mark.json) · [Replay](split_mark.py) · [Checks](test_split_mark.py) · [Split question](singlet_cuts.md#an-extra-question-for-the-holders)

## Trial

Use the [mobile pair of lines](../row_14/mobile_charge.md) on either ten-holder guide with one vacancy and a parked companion. The receipt identifies the Level 202 radius 7,904 path and manifest from release `20261203-electric-seams-v1`, SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. These are simulated follow-ups. At any chosen visit boundary copy just the binary answer S to whether any cut separates two contiguous colour singlets. Keep no location or colour label. Leave the pointer isolated. On the blank arm omit this operation. In both arms let the registered exchanges and electric writes continue. For the end comparison use the first opportunity **before** exchange on link 8, including the current visit if due.

To measure D, use separate copies at each of the four successive visits. Record the mean of the sum of the nine squared electric cuts divided by 108, then on fresh trials ask each active pair for its odd frequency. Sum the four electric means and add π/2 times the nine frequencies. Any constant parked price cancels. Direct application of each visit generator checks the sum. The initial electric means agree exactly because the split question preserves each electric layout. On a control with a lower already at the left end and a colour singlet on the rest, S is certain and the **entire** effect vanishes.

## Scope and errors

For each starting offset the receipt lists four visits. Each gives the electric row then the active odds in the recorded layer order. Each row gives four blank readings followed by four marked readings, in billionths. Prepare line 1, line 2, and equal sums with relative factors 1 and i. For the resulting four differences a,b,x,y the response matrix has diagonal a,b and upper entry x−(a+b)/2 + i[(a+b)/2−y]. The test checks both leading minors after subtracting the required margin. This covers every coherent input and mixture. Later whole sweeps only change the two phases.

Allow .00002 absolute error per reported mean or frequency, including preparation. The two arms give twice this error. For D multiply by 4 + 9π/2, allowing another 9 × 10⁻⁹ for rounding π/2. The matrix norm error is below four times the resulting per-setting error by maximum row sum. This costs less than .003 against nominal lower bounds .468 and .392, and at most .00016 for the end sign alone.

This tests the disturbance of leaving an ideal record. It uses no long-delay averaging. The immediate response D can vary during further free motion. Neither its size nor the single sign is the conserved price or a direct measurement of the apparatus work.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_split_mark"
.venv/bin/python -B -W error -m "$p.split_mark"
~~~
