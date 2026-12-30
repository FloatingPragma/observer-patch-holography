# A new bit on each of four payments

[Repeating the purchases in the long apparatus](link/WORK.md) changes the prices. The inequality here applies to the striped opening.

**Pricing only new information still excludes two guide periods for this opening at the exact optical price.** That conclusion assumes a common price floor from the optical comparison. It does not measure the conversion between the two clocks.

This is level-indexed repair v0.1 in bounded Level 202 windows. The final law remains open. [Plan](NEWS.md) · [Local writers](news_runs.py) · [Receipt and price checks](news.py)

## 2a · What the receivers learn

On the ordinary radius 52 striped opening in windows 55 and 59, supply four independent switches. Each enables a writer at the end of the intake containing a local trigger. The last three triggers are themselves receivers of the preceding payment. No later grant enters the timing run.

| Writer | Local trigger | End of intake | Issue | Receiver | First receipt |
| --- | --- | ---: | ---: | --- | ---: |
| 62737 | First from 63112 | 2 | 4 | 62742 | 2 |
| 62742 | First from 62737 | 3 | 4 | 62737 | 5 |
| 62737 | First from 62742 | 5 | 6 | 62832 | 6 |
| 62832 | First from 62737 | 6 | 7 | 62737 | 7 |

Every row passes all eight comparisons of the other three switches in both windows. The receiver's earlier entries agree byte for byte. The indicated receipt changes by precisely that bit. With all switches on, each payment delivers information new to its receiver. Erasing payloads restores the signed traffic through settlement at all four stations. The supplied writers affect the information. They do not measure energy.

## 2b · Pricing the opening

62737 pays 62742 at entries 4 and 10. Let T be the duration between those issues. The four transmissions above must fit inside T by the order of the matched entries. The first return is witnessed by 62742 and the second by 62832. No assumption about equal return times is necessary.

On separate copies with all four switches enabled, repeat the [96-unit purchases](../../../../../../../../particle_identification/photon/three_flights/pilot/radar/source/retained/common_clock/witness/leg_time/README.md) at 62737, 62742 and 62832. The signed books at the four stations match the earlier purchases after removing payloads. The squared work lengths on the two contacts are again 193/288 and 192/288. Each contact occurs twice.

Write G for a period of the guide pilot. The [exact optical comparison](CONVERSION.md) assigns a price g in guide periods per work unit from the four-period difference between two routes. If each first delivery takes at least g times its work length in those units, then

$$T/G \geq 2g\left(\sqrt{193/288}+\sqrt{192/288}\right) > 2.00785.$$

The right side before rounding lies between 2.00785 and 2.00786. At T/G = 2 the price cannot exceed about 0.61158, below the optical value of about 0.61398. The half-period tolerance still admits a price of 0.609200 in this test. The [older comparison](CONVERSION.md#a-test-with-the-optical-reading-fixed) needed a floor even for repetitions. Here all four receipts distinguish independently switchable messages. This test needs neither uniform time per passage nor the [two fixed directed responses](FLIGHT.md). Whether work prices travel time, whether the guide reading is exact, and whether the two clocks agree at that resolution remain open.

Run `python -IBS news.py` here. With native dependencies run `python -IB news_runs.py` for the [archive](news.json.xz), SHA-256 `ff45e63d758f5953c979addaa05e5e8abe54d2a4eb11eafb10869b6c00fafc6c`.
