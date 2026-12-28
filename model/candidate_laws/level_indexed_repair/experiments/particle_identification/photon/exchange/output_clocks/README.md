# An output observer can hear the mixer clock

On opening 15, stations 1301 and 1311 each hear the same answer on their **own first receipt**. Mixer 1676 reports credit **2** when both sources reach it before its first payment and **1** when the second source is delayed. Both detectors still count exactly one exit. The report survives the removal of every source label. On opening 2, even a single source can advance the mixer to credit 2 before the right detector hears from it. Here the same two detectors cannot recover the timing choice from any of their delivered mixer marks. [First-hand reports](delivered.json) · [Preparation and controls](PLAN.md)

## 2a and 2b · Which reading distinguishes the releases?

Seat the native reporting clock at the mixer. Seat its receiving observer at each output in turn on matched copies. Preserve the physical doors, grant schedules, local priority orders and both unmarked output journals. The table gives the pair of **first** reports, left then right. It repeats on a second analyzer with one different opening door. All four openings are equally enrolled.

| Opening | Both reach mixer before it pays | One arrives after it pays | First source fully collected before second launch |
| --- | --- | --- | --- |
| 42 | (2, 6) | (1, 6) | (1, 6) |
| 2 | (4, 2) | (4, 2) | (4, 2) |
| 15 | (2, 2) | (1, 1) | (1, 1) |
| 0 | (4, 2) | (4, 1) | (4, 1) |

**A balanced test with a timing witness on every trial.** Give openings 42 and 0 equal weight. Either source alone always reaches the left counter on 42 and the right counter on 0. Use this solo calibration to choose the witness on a two-source trial. That same station collects on its first local credit and has already received mixer mark 2 for overlap or 1 for either delay. It decodes this binary choice on every enrolled trial. The pair splits on opening 0 and stays together on 42, giving **½ splits** under all three schedules on both analyzers. Thus the timing-independent result persists on a balanced sample where a counting observer can actually tell that the arrival order changed. This subset was identified from the deposited calibrations.

For an equally likely choice between the first and third schedules, the two first reports together achieve **7/8** correct on either analyzer. The tie on opening 2 persists through both complete report sequences. At best the complete unmarked payment words alone yield **1/2**. With all three schedules equally enrolled, the corresponding maxima are **7/12** and **1/3**. These are exact rates on the listed preparations. Either output alone gives a positive distinction on opening 15. Pooling the outputs elsewhere uses the stated correspondence between matched preparations.

Each station collects a solo release no later than its first credit whenever it collects one at all. Setting both acceptance windows from that calibration gives **zero splits in every timing condition**, including the fully separated releases. Extending the windows to clearance gives splits in half the primary openings and three quarters on the second analyzer, again at every timing. In fact every collector payment has the same local date at fixed opening under all three schedules. Copying a mixer clock therefore lets a detector hear a change in its input history even when the split statistic has no timing dependence. A remote clock report alone cannot establish two-photon interference or electromagnetic identity. [Original two-source comparison](../README.md) · [Time-resolved optical comparison](https://arxiv.org/abs/2005.14696)

The independent reader matches each paid ticket and computes the latest mixer credit in the causal past of each output receipt. It reproduces all 160 records across the two analyzers, both reporter locations and both output stations, including zero at the quiet-reporter control. These are finite simulated experiments on the specified prepared Level 202 sphere. Run `python3 -IBS read.py` for the independent check and `python3 -IB acquire.py` to reacquire every record on physical collars of widths 12 and 13. [Checker](read.py) · [Native service experiment](acquire.py)
