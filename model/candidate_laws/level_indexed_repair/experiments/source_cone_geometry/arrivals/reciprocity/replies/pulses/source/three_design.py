"""Three co-driven clocks, two matched ticket chains and the withheld contacts."""

from itertools import combinations, combinations_with_replacement

PATHS = ((273, 368, 329, 560, 567),
         (275, 524, 527, 522, 539),
         (277, 282, 267, 356, 381))
ROUTES = ((370, 375, 372, 331, 334, 333, 562, 573, 574, 571, 564, 611, 614, 609, 520),
          (370, 375, 372, 379, 382, 377, 354, 359, 352, 265, 270, 269, 280, 287, 284))
INPUTS = ((520, 273), (284, 275), (370, 277))
WITHHELD = ((375, 368), (520, 527), (287, 282), (370, 381))
WEIGHTS = (1, 3, 8, 21, 55)
SITES = sum(PATHS, ())
SUPPLIERS = set().union(*ROUTES, (532, 537, 542, 613))
TURNS = 260
TICKETS = range(206, 253)
HEADS = tuple(p[0] for p in PATHS)
MENU = [case for n in range(3) for case in combinations_with_replacement(SITES, n)]
TRANSFER = [(), *((u, u) for u in SITES), *combinations(HEADS, 2)]
SETTINGS = ((52579, False, MENU), (53461, True, TRANSFER))
