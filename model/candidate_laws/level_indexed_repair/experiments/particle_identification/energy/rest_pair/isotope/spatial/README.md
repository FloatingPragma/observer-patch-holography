# Weighing one frequency-selected chamber packet

**The independently calibrated chamber grating breaks the red-only mass degeneracy.** After the pump selects the red or higher packet, its response to two phase impulses predicts the work on the held sixth-level packet. From all three, Ada and Bea bound the common **kinetic mass coefficient to 0.99989856–1.00011099 in chamber units**. The experiment uses the original fixed spatial grating, energy-delay conversion and radial-bin calibration. The fitted property belongs to the mounted radial generator. [Earlier red-only comparison](../README.md) · [Independent grating and aperture calibration](../../../../../../openwave/MEASUREMENTS.md#ow-02--what-does-the-grating-weigh)

### What arrived on the observers’ clocks

We regenerated each driven packet and checked all 15 original power, spatial and aperture words before applying a new grating. On matched copies we applied no impulse, an alternating sign on consecutive radial bins, or a laboratory wave number of +24 or −24. The signed survival meter reads the energy after each operation at two commissioned delays. Ada and Bea received the resulting eight codes per preparation in their own paid notebooks. Complete Level 4 and bounded Level 202 give identical intervals. [Original frequency-selected measurements](../../../../../../openwave/chamber/line_weights/pulsed/README.md) · [New acquisition](acquire.py) · [New books](books.json.gz)

| Sixth-level work, same normalized packet | Forecast using red, higher and the earlier sixth-level spatial gradient | Held reading |
| --- | ---: | ---: |
| Alternating signs | 511.9383–512.0451 | 511.9732–511.9898 |
| Average of +24 and −24 | 237.8510–237.9246 | 237.8752–237.8918 |

Each interval rounds outward in chamber energy units. On the higher packet the two positive works both reverse sign after a preliminary alternating sign is applied. That operation preserves every bin population. The red and higher data fix the forecast before the sixth-level impulse words enter the reader. [Design and controls](PLAN.md)

### Why the two impulses constrain mass

Let the real nearest-neighbour matrix elements be $-K/2$ at bin spacing $h$. Its kinetic mass in the grating and dwell units is $m=1/(Kh^2)$. On the normalized packet define $C=\mathrm{Re}\sum_{\ell,j}\bar\psi_{\ell,j}\psi_{\ell,j+1}$. The previously measured gradient $G$ is $1-C$ plus a nonnegative angular contribution, so $1-G\le C\le1$. Multiplying the packet by spatial phases changes the nearest-neighbour energy. Every diagonal potential cancels from the work, and averaging opposite impulses cancels the term odd in the incident current. Hence

$$W_\pi=2KC,\qquad \frac{W_{24}}{W_\pi}=\frac{1-\cos(24h)}{2}.$$

The ratio fixes $h$ on the original short-spacing branch $0<24h<\pi$. The gradient and $W_\pi$ then bound $K$ without a potential or line-intensity fit. At level 6, $h$ is **0.06249816–0.06250211** and $K$ is **255.98663823–256.00875814**. The reader uses rational cosine bounds and allows quantization and the two-delay energy error for generator norm at most 1280. This is a test of uniform hopping in the enrolled radial channels; a separate fit to each grating would not test a common mass. [Exact reader](read.py)

For a single mass fitted to all three exposures, two compatible values can differ by at most **0.021245%**. The terrestrial hydrogen-to-deuterium change of reduced mass, **0.027210%**, exceeds that bound. This is a resolving-power comparison on one installed generator. No second nuclear mass was prepared. Changing the grating ruler or the dwell-to-energy calibration reopens a scale freedom. A mass for the freely travelling repair excitation would require an independently established coupling of that same excitation to this instrument. [Terrestrial mass inputs and two-reference test](../README.md) · [Separate masses on the three packets and whole-pair recoil](CONSTITUENTS.md)

Run `python3 -IBS read.py` for the original spatial records, new impulse books and exact bounds. Run `python3 -IB acquire.py` with the native dependencies to reacquire both levels.
