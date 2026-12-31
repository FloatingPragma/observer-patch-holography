"""Two local comparison sites and four routes between them."""

from itertools import product

ARMS = ((770, 775), (780, 211, 220), (771,), (799, 796, 773, 898))
ENDS = (197, 774)
PAYERS = {197: (770, 220), 774: (771, 773)}
MAIN = (197, 198, 193, 32, 641, 896, 769, 774)
ROUTES = tuple((197, *left, 193, 32, 641, 896, *right, 774)
               for left, right in product(((198,), (770, 775, 768)),
                                          ((769,), (903, 898, 773))))
SITES = set().union(*ARMS)
SUPPLY = set().union(*ROUTES, (196, 214, 223, 772, 783, 787, 794, 921))-SITES
TURNS = 254
ANCHOR = 120
HOLD = 100
TERMINALS = tuple(path[-1] for path in ARMS)
CASES = [(None, ()), *((None, (p[0],)) for p in ARMS), (None, TERMINALS),
         (32, ()), (32, TERMINALS), (214, ())]
SEEDS = (54709, 55313)
