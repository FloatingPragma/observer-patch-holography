"""Link phases, two plane orders and a spin-insensitive occupation test."""

SEED = 4077605835
ATTEMPTS = 2**55
XY, YZ = (0, 1), (1, 2)
SCHEDULE = (
    (0, (), ()),
    (2, (XY,), (XY,)),
    (4, (XY,), (XY,)),
    (3, (XY,), (XY,)),
    (3, (YZ,), (YZ,)),
    (3, (XY, YZ), (XY, YZ)),
    (3, (XY, YZ), (YZ, XY)),
)
