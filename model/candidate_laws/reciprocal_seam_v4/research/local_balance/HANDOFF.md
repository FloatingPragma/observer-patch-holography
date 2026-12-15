# Can a second holder recover a recorded launch?

## Decisions before the recovery trials

Use the same charged guide and three-site neutral tags as
in [the payment test](../turning_scale/BATTERY.md). Supply
the tag transition between its bottom two modes on each
side. Compare the single stationary store with just one
local port. Keep the free generator on during the contact.
Take a contact rate of the neutral exchange divided by 512
and an exposure of 8,192 matched counts.

A one-ended matrix pilot at address zero tested divisions
from one through 4,096. At 512 the launch frequency was
about .999982 on both lines and banks. Its accepted energy
was about .392701. Omitting the matching idle prices gave
about .000507 launch frequency. Giving the tag twice its
spacing gave about .000043. The choice of controls and
exposure uses these results and the measured spectrum.

* L keeps the charge transfer bit at address (0,0,0).
  Apply no correction to the guide. After one, seven or
  26 continuing records R couples at (1,2,3) on the same
  guide. R has a separate store initially ready to receive
  the stock or vacancy and to charge its own tag. Keep all
  four joint outcomes including the trials where L failed.
* Test both banks and both lines. Predict joint delivery
  above .999 at each stop for the matching line and below
  .001 for the perpendicular line on a fresh copy. Test
  R with the same equipment on a blank. At seven counts
  launch an equal coherent combination and compare with
  the same combination at R. Copying which line on input
  should bring recovery within .002 of one half.
* Predict the sign of the recovered charge from the bank.
  Check the signed field and the triangular comparisons.
  Test the measured work of L against the independent local
  price interval. Include refused launches and give a bound
  on the price conditional on L reporting success. Price
  the switches on both sides. Retain the compensated field
  and auxiliary occupations.
* Use seed 1847 for the detector trials. Keep the existing
  [counting budget](CLOCK.md#why-ten-lines) across these
  trials and the earlier local readings. These are fresh
  simulated measurements on the same construction. The
  clocks, tag encoding and coherent controls are supplied.
