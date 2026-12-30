# The second echo closes the gap in the caller's count

The caller …788046 sends six grants into the ordinary repair and listens for a direct answer from …788043. As soon as that answer arrives, it admits the next six. The reflector receives no extra funding. An observer can identify each round trip from the ordinary outgoing and incoming tickets on their two uninterrupted journals.

| On the first two reply-triggered volleys | First return, caller receipts after issue | Second return, caller receipts after issue | Relative order of the same three intervals on each clock |
| --- | ---: | ---: | --- |
| C formed through its donor | 2 | 2 | The reflector's window lies inside the caller's |
| C vacant | 1 | 3 | The caller's window lies inside the reflector's |
| One grant placed directly at C | 1 | 3 | The caller's window lies inside the reflector's |

The two sites B and C took no part in these two volleys. Independent purchases on copies before and after each volley reproduced their opening prices. Every arm sums to four caller receipts across the two measured round trips. This rejects the forecast of one extra receipt on every echo. It also gives a more discriminating observation than the sum. The same two windows reverse their nesting. The [order proof and timing controls](order/README.md) identify the four receipts and the timing convention needed for the reversal to imply a change in relative elapsed periods.

Each preparation continued for 48 actual replies, on two bounded Level 202 collars. With admission on reply the formed-source round trip took more receipts than its vacant counterpart on 17 volleys, the same number on 10 and fewer on 21. Waiting for full settlement before commissioning each next volley gave 21, 13 and 14 respectively. Later volleys involved the source. The two collar widths reproduced these counts and the undisturbed first-two comparison.

The direct-ticket check tests a specific calibration. Suppose each observer's receipt clock has a constant period and every bracketed direct payment takes one constant transit time in its direction. Allow separate offsets in the outward and return fits. Every issue lies between its local receipt and the next, and every arrival has a known receipt number. Comparing all eligible tickets in each direction eliminates its offset. On the two undisturbed volleys, these direct constraints allow a reflector-to-caller period ratio strictly between ½ and 3/2 on the formed arm. Each control already requires the ratio to be both below and above one. Adding the order of all the other signed entries gives the tighter bounds in the order proof. No arm supports those steady clocks and stationary transits over the full 48 volleys. A physical redshift or travel time requires a clock standard and a calibrated free signal on this preparation.

[Plan fixed before acquisition](PLAN.md) · [Signed books](books.json.gz) · [Receipt reader](read.py) · [Native acquisition](acquire.py)

Run `python3 -ISB read.py` for the standard-library reader and `python -IB acquire.py` in the reference simulator environment for native reacquisition. Both compare the deposited evidence. The acquisition archive includes full source bids and the signed transfers of side payments as well as the caller–reflector tickets.
