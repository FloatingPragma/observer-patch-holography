"""Draw the actual retained strips, joining the triplet wrap at zero."""

import json
from . import read


def svg(data):
    n = data["grid"]
    rows = []
    for i, *runs in data["strips"]:
        for lo, hi in runs:
            rows.append(((i + n // 2) % n - n // 2, lo, hi))
    if not all(-80 <= k <= 260 and hi <= 344 for k, _, hi in rows):
        raise ValueError("change the axis limits")

    def point(x, y):
        return f"{260 + 2 * x:.3f},{736 - 2 * y:.3f}"

    outline = "".join(f"M{point(k, lo)}h2v{-2 * (hi - lo)}h-2Z" for k, lo, hi in rows)
    parts = [
        """<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 960 850" font-family="sans-serif" font-size="18" fill="#162e41">
<title>Conditional phase bounds from the 512 first releases</title>
<desc>The retained cells form a band between zero and one third of a turn on the doublet axis. The nominal point lies inside. A stopped hand lies outside.</desc>
<rect width="960" height="850" fill="#fff"/>
<path d="M100,48H780V736H100Z" stroke="#7191a3" fill="#f4f7fa"/>"""
    ]
    for k in (-64, 0, 64, 128, 192, 256):
        x = 260 + 2 * k
        parts.append(
            f'<path d="M{x},48V736" stroke="#c4d2db"/><text x="{x}" y="768" text-anchor="middle">{k / n:g}</text>'
        )
    for k in range(0, 321, 64):
        y = 736 - 2 * k
        parts.append(
            f'<path d="M100,{y}H780" stroke="#c4d2db"/><text x="88" y="{y + 6}" text-anchor="end">{k / n:g}</text>'
        )
    parts.append(f'<path d="{outline}" fill="#8dcebd" shape-rendering="crispEdges"/>')
    a, b = data["phases"]
    parts.append(
        f'<path d="M260,736L{point(330 * a / b, 330)}" stroke="#6855a0" stroke-width="4"/>'
    )
    parts.append(
        f'<circle cx="{260 + 2 * n / 12:.3f}" cy="{736 - 2 * n * b / (12 * a):.3f}" r="8" fill="#253e45"/>'
    )
    parts.append("""<circle cx="260" cy="736" r="8" fill="#bd4f33"/>
<text x="280" y="718" fill="#a3442a">Stopped</text>
<text x="452" y="304">Nominal</text>
<path d="M636,196h69" stroke="#8dcebd" stroke-width="18"/>
<text x="722" y="202">Retained cells</text>
<path d="M636,242h69" stroke="#6855a0" stroke-width="4"/>
<text x="722" y="248">Common rate</text>
<text x="100" y="30">Doublet phase in turns</text>
<text x="440" y="814" text-anchor="middle">Triplet tangent phase in turns</text>
</svg>""")
    return "\n".join(parts)


if __name__ == "__main__":
    print(svg(json.loads((read.HERE / "results.json").read_bytes())))
