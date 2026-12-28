# Home 564 learns what home 66 saw

**2a · Source and detector readings.** The earlier five pulse marks give homes 434 and 564 identical journals on two different source preparations. Home 66 can tell them apart. At its own entry 3924, credit 1961, it receives ticket (43,2,657). The receipt carries the first test pulse on one preparation. On the other, 66 receives the enrolled ticket with only a reference mark in the original five-mark experiment. The new detector gives each answer a positive code. It reserves the two test bits at 434 and uses two spare bits for 66's reply. Every home reproduces every original action and both original test bits. [Original five-mark measurement](../README.md) · [Protocol](PLAN.md)

| Ordinary source doses at 0, 3 | Home 0 issues / receipts | Home 3 issues / receipts | 66's reading | Answer delivered to 564 |
| --- | --- | --- | --- | --- |
| 0, 1 | 2 / 2 | 3 / 2 | First test pulse present | Yes, from 491 at entry 3976, credit 1987 |
| 2, 0 | 11 / 9 | 8 / 8 | First test pulse absent | No, from 491 at entry 3976, credit 1987 |

Both sources started and finished their preparation with one resident unit. Each can recover its number of new grants by subtracting its incoming receipts from its issues on that local interval. The native admission record at home 3 on the first preparation contains one unit, and the admission at 0 on the second contains two. Both preparations also fund 9, 4 and 1 equally. The later illumination adds the same eleven units at 26 and ten at 144 each time. [Source journal endpoints](readings.json)

**2b · A shared answer.** The first eligible direct listener in the order of 66's payments is **95**, which receives the answer at entry 3960, credit 1979. Home 564 receives it before clearance on ticket **(491,2,652)**, between its first test-pulse receipt at 1985 and its second at 1989. A 42-transfer path is certified on each preparation by matching every issue with its receipt and following the order in each relay's notebook. Muting only 66's reporter preserves its pulse reading and removes every copy of its answer at 95 and 564. Thus 564 can distinguish these two enrolled source inventories by a shared measurement. Relating its pulse interval or 66's answer to gravitational source strength still requires independent calibration. [Native records](books.json.gz) · [Dated paths](readings.json)

Run `python3 -I -S -B compare.py` for the independent readback, or `python3 -I -B compare.py --native` to regenerate the four native experiments and compare them with the saved books.
