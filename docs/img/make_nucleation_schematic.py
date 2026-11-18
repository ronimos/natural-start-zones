# Draws docs/img/nucleation_schematic.svg. Usage: python docs/img/make_nucleation_schematic.py docs/img/nucleation_schematic.svg
import math, sys
out = sys.argv[1]
W = 280                     # panel width
XS = [i * 0.5 for i in range(int(W / 0.5) + 1)]
XC = 150                    # steepest point of the slope

def phi(x):                 # slope angle (deg): gentle above, steep roll in the middle, gentle below
    return 12 + 40 * math.exp(-((x - XC) / 55) ** 2)

# integrate ground profile
G = [(0.0, 0.0)]
for x0, x1 in zip(XS[:-1], XS[1:]):
    G.append((x1, G[-1][1] + (x1 - x0) * math.tan(math.radians(phi((x0 + x1) / 2)))))
drop = G[-1][1]
Y0 = 100
scale_y = 150 / drop        # fit total drop into 150 px (vertical exaggeration kept mild)
def ground(x):
    i = min(int(round(x / 0.5)), len(G) - 1)
    return x, Y0 + G[i][1] * scale_y
def normal(x):
    xa, ya = ground(max(x - 0.5, 0)); xb, yb = ground(min(x + 0.5, W))
    tx, ty = xb - xa, yb - ya; n = math.hypot(tx, ty)
    return ty / n, -tx / n   # points up, out of the slope
def tangent(x):
    nx, ny = normal(x); return -ny, nx
def thick(x, pillow=True):
    return 13 + (20 * math.exp(-((x - XC) / 32) ** 2) if pillow else 0)
def off(x, d):
    gx, gy = ground(x); nx, ny = normal(x); return gx + nx * d, gy + ny * d

def pts(seq): return " ".join(f"{x:.1f},{y:.1f}" for x, y in seq)
def panel(ox, n):
    s = [f'<g transform="translate({ox},0)">']
    top = [off(x, thick(x)) for x in XS]
    gnd = [ground(x) for x in XS]
    s.append(f'<polygon points="{pts(gnd + [(W, 265), (0, 265)])}" fill="#d1d5db"/>')
    s.append(f'<polygon points="{pts(top + gnd[::-1])}" fill="#dbeafe" stroke="#93c5fd"/>')
    s.append(f'<polyline points="{pts([off(x,1) for x in XS])}" fill="none" stroke="#f59e0b" stroke-width="2" stroke-dasharray="5 3"/>')
    def seg(a, b, w=6):
        return f'<polyline points="{pts([off(x,1.5) for x in XS if a <= x <= b])}" fill="none" stroke="#c2410c" stroke-width="{w}" stroke-linecap="round"/>'
    if n == 1:
        s.append(seg(XC - 8, XC + 8))
        px, py = off(XC, thick(XC) + 6)
        s.append(f'<text x="{px+6:.0f}" y="{py:.0f}" font-size="11.5" fill="#1e3a8a">wind pillow</text>')
        for k, (wx, wy) in enumerate([(4, 74), (16, 86), (4, 98)]):
            s.append(f'<line x1="{wx}" y1="{wy}" x2="{wx+44}" y2="{wy+8}" stroke="#6b7280" stroke-width="1.6" marker-end="url(#ahg)"/>')
        s.append('<text x="4" y="68" font-size="11" fill="#6b7280">wind</text>')
        lx, ly = ground(225)
        s.append(f'<text x="{lx-8:.0f}" y="{ly+22:.0f}" font-size="11" fill="#92400e">weak layer</text>')
    if n == 2:
        a, b = XC - 32, XC + 32
        s.append(seg(a, b))
        for x, sgn in ((a, -1), (b, 1)):
            tx, ty = tangent(x); px, py = off(x, 9)
            s.append(f'<line x1="{px+sgn*tx*4:.1f}" y1="{py+sgn*ty*4:.1f}" x2="{px+sgn*tx*24:.1f}" y2="{py+sgn*ty*24:.1f}" stroke="#c2410c" stroke-width="1.8" marker-end="url(#ahr)"/>')
    if n == 3:
        a = 70
        s.append(seg(a, W - 4))
        # crown: jagged fracture through the slab at the upslope end
        nx, ny = normal(a); tx, ty = tangent(a); gx, gy = ground(a); t = thick(a)
        z = [(gx + nx * d + tx * j, gy + ny * d + ty * j) for d, j in ((0, 0), (t * .35, 3), (t * .65, -3), (t, 1))]
        s.append(f'<polyline points="{pts(z)}" fill="none" stroke="#111827" stroke-width="2.2"/>')
        cx, cy = off(a, t + 8)
        s.append(f'<text x="{cx-30:.0f}" y="{cy:.0f}" font-size="11.5" fill="#111827">crown</text>')
        # downslope arrow above the slab
        x1, x2 = 95, 125
        p1 = off(x1, thick(x1, False) + 30); p2 = off(x2, thick(x2, False) + 30)
        s.append(f'<line x1="{p1[0]:.1f}" y1="{p1[1]:.1f}" x2="{p2[0]:.1f}" y2="{p2[1]:.1f}" stroke="#374151" stroke-width="1.8" marker-end="url(#ah)"/>')
        s.append(f'<text x="{p2[0]+6:.0f}" y="{p2[1]-4:.0f}" font-size="11.5" fill="#111827">slab slides</text>')
    s.append('</g>')
    return "\n".join(s)

T = lambda x, y, txt, size=12.5, w="normal", c="#111827": f'<text x="{x}" y="{y}" text-anchor="middle" font-size="{size}" font-weight="{w}" fill="{c}">{txt}</text>'
H = 375
svg = [f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 960 {H}" width="960" height="{H}" font-family="Helvetica, Arial, sans-serif">',
 '<title>Proposed shear-nucleation sequence for a weak-layer crack under a natural dry slab avalanche</title>',
 '<defs>',
 '<marker id="ah" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" orient="auto-start-reverse"><path d="M0,0 L10,5 L0,10 z" fill="#374151"/></marker>',
 '<marker id="ahr" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="6" markerHeight="6" orient="auto-start-reverse"><path d="M0,0 L10,5 L0,10 z" fill="#c2410c"/></marker>',
 '<marker id="ahg" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="6" markerHeight="6" orient="auto-start-reverse"><path d="M0,0 L10,5 L0,10 z" fill="#6b7280"/></marker>',
 '</defs>',
 f'<rect x="0" y="0" width="960" height="{H}" rx="10" fill="#ffffff"/>']
heads = [("1. A hotspot passes the threshold", "wind loads the steepest part of the slope"),
         ("2. The crack grows slowly", "confined, slow shear slip; no running crack yet"),
         ("3. Critical length → release", "classical fracture takes over")]
caps = [("local shear stress τ &gt; τ_thresh", "on a small patch of the weak layer"),
        ("growth races sintering (healing); slip", "between the crack faces slows re-bonding"),
        ("the crack runs and the slab releases", "(propagation is a separate question)")]
for i, ox in enumerate((20, 340, 660)):
    cx = ox + 140
    svg += [T(cx, 30, heads[i][0], 16, "bold"), T(cx, 48, heads[i][1], 12.5, c="#4b5563"), panel(ox, i + 1),
            T(cx, 287, caps[i][0]), T(cx, 305, caps[i][1])]
svg += ['<line x1="40" y1="329" x2="920" y2="329" stroke="#374151" stroke-width="1.5" marker-end="url(#ah)"/>',
        T(480, 355, "time to release T ≈ α / (τ − τ_thresh): the larger the excess stress, the sooner the crack reaches critical length", 13),
        '</svg>']
open(out, "w", encoding="utf-8").write("\n".join(svg) + "\n")
