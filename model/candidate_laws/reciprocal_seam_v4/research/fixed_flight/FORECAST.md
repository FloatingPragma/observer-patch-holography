# What must the phase and flight detectors see?

**L and R each predict the first crossing at count three.**
On the branch with one supply per tip, each side gets one
moving preparation. The [training code](training.py) takes
one tag moment, two spatial comparisons and three comparisons
each on a blank and a loaded guide. Use the records at count
two. All price units refer to a matched exposure on that side.

| Reading | L | R |
| --- | ---: | ---: |
| Tag moment clicks | 82805659 | 82803864 |
| First spatial comparison | 3665981363 | 3666040468 |
| Second spatial comparison | 3665957088 | 3666004088 |
| Phase advance | π/4 | π/4 |
| Speed coefficient in outer spacings per count | .78464 to .78628 | .78464 to .78627 |
| Signed price in phase units per count | .11493 to .11923 | .11504 to .11934 |

At the fourth link in the positive direction the first three
predicted excesses on local release are within .00002 of
.00020, .02271 and .13370 on both sides. The respective
allowances including count error are .00461, .00730 and .01000.
The threshold in the [plan](PLAN.md) is .0625.

[The reader](reader.py) fixes the remaining predictions at
all 32 terminals and for each measured phase in the reserve.
Use the reading from the spatial comparison on each reserved
input. The temporal prediction takes no clicks from that
launch after release. The detector alignment control uses
a relative phase of π/12. Its training price lies inside
.05425 to .05845. The ordinary predictions use aligned detectors.
