# How the three calendars can agree

**2a and 2b · OW-03/30.** A single calibration on the blank times the [wave comparison](../FIT.md) on all 63 other preparations. Each intervening mark falls halfway between primary marks. The relative clock offsets stay fixed across preparations. A common convention puts all three first primary marks at the same date. At a quarter period there really is a payment, but it cannot distinguish the two proposed signals.

[Reader](read.py) · [Observer records](../../../independent_time/books.json.gz) · [Earlier calendars](../../../independent_time/README.md) · [Timing hypothesis](../../../independent_time/DOORS.md)

Use the same Level 202 opening, readers 65266, 65180 and 64128, both scans. Assume a single date per intake. Give a matched transfer from intake $i$ at $x$ to intake $j$ at $y$ the duration

$$t_y(j)-t_x(i)=h_x(I_i)+f_{xy}.$$

Positive handling time depends on the sender and its unordered payer set, including outside payers. Positive flight time depends on direction. Assume these functions transfer between launches. The earlier third-period calendar required fewer equalities. This test uses all 52 books, including the signal circuits, and a stronger timing hypothesis.

## How to compare clocks

1. Take the first 80 intakes on each book of the blank in scan zero. Match both ends by direction, ordinal and payload. Eliminate intake dates by equating signed sums on paths with common endpoints. From 5,196 transfers this gives 267 independent equations in 419 duration variables. Let $q$ be half the first gap at 65266.
2. From that first intake take a signed matched path to one reference intake per station, the first intake for each reader. Write $p_x$ for its elapsed sum and $n_x$ for its forward minus backward passage count. Subtract $b_x=p_x-n_xq$ from that station’s dates. At all three readers $n_x=0$.
3. Keep an edge for comparison only when the blank equations imply exactly $h_x(I)+f_{xy}=q+b_y-b_x$. Test by integer elimination. On each release use just its first twelve intakes per station. The retained payments connect all 36 reader marks. Measured from the first left mark, every reader’s corrected dates are $0,2q,4q,\ldots,22q$. This checks 4,608 dates including the repeat scan. The primary period is $T=4q$. The test is retrospective and uses other books, sometimes later ones.

The blank fixes differences between launches, even when the offsets themselves are unknown. In any admissible calendar the same-index reader differences are $b_y-b_x$ throughout. The reader checks a positive solution with all handling and flight times equal, so synchronized reader dates are possible. Adding a small station shift to its dates and the destination minus source shift to each flight preserves every comparison. Thus raw simultaneity and the one-way flight remain conventional.

## What happens at the quarter period?

The first primary intake at 65180 funds a payment to 65171. That worker receives it at intake two and answers 65180 at its intervening mark. Both passages cost $q$ after correction. The first six recorded operations at 65171 are identical on every launch. Keeping the middle launch fixed also preserves the complete prefixes at 65180 through the first intake and all three neighbours through intake two, including the corresponding issues. Thus no function of those prefixes can distinguish **fff** from **off** or **ffo**, or **ooo** from **oof** or **foo**, as the central wave value would. A detector measuring that quarter value must obtain another distinction. The central reader has no intake between the two marks.

Run `python3 -IBS read.py` here. The comparison establishes dates under the stated assumptions. It establishes neither a wave speed nor a rest frequency.
