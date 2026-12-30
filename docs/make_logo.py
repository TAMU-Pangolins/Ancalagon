#!/usr/bin/env python3
"""Ancalagon logo: a sleeping dragon curled along DRAGON's real design orbit.

The body centreline is the separator's design trajectory (Ancalagon DUMP_CHAIN_GEOMETRY):
target -> Q1 Q2 -> D1 (50 deg) -> Q3-Q7 -> E1 (20 deg) -> Q8-Q10 -> D2 (75 deg) -> Q11 Q12
-> E2 (35 deg) -> Q13 Q14 -> final slits, a 180-degree U-turn seen from above. The head rests
at the gas target, facing upstream; Ancalagon the Black (Silmarillion), ember-lit; smoke rises from the nostril inside a honeycomb of 30 BGO
hexagons; the 14 quadrupoles are bands of bright scales; the tail tip is at the end detector.
"""
import math
import sys

import numpy as np
from fontTools.pens.svgPathPen import SVGPathPen
from fontTools.pens.transformPen import TransformPen
from fontTools.ttLib import TTFont

W, H = 900, 1060
S = 0.50                                  # px per cm of beamline
X0, Y0 = 255, 318                         # screen position of the target (z=0, x=0)


def to_px(x, z):
    return X0 + z * S, Y0 - x * S        # mirrored: the body curls belly-inward under the head


# ------------------------------------------------------------------ design orbit
def orbit():
    """(x, z) cm along the design orbit, entry points and bends from the chain dump."""
    bends = [((-0.191, 255.0), 0.0, 100.0, 50.0), ((-339.407, 586.431), -50.0, 200.0, 20.0),
             ((-729.014, 740.788), -70.0, 81.3, 75.0), ((-979.802, 488.107), -145.0, 250.0, 35.0)]
    pts = [(0.0, 175.0)]
    for (x0, z0), th, R, phi in bends:
        pts.append((x0, z0))
        t = math.radians(th)
        d = np.array([math.sin(t), math.cos(t)])
        n = np.array([-math.cos(t), math.sin(t)])
        for f in np.linspace(0, math.radians(phi), 40)[1:]:
            p = np.array([x0, z0]) + R * math.sin(f) * d + R * (1 - math.cos(f)) * n
            pts.append(tuple(p))
    pts.append((-1025.1, -61.2))
    # tail tip: curls back down toward the head (tucked), past the end detector
    x0, z0 = -1025.1, -61.2
    R = 55.0
    for f in np.linspace(0, math.radians(200), 50)[1:]:
        pts.append((x0 + R * (1 - math.cos(f)), z0 - R * math.sin(f)))
    return pts


def resample(pts, step=4.0):
    p = np.array(pts, float)
    seg = np.hypot(*np.diff(p, axis=0).T)
    s = np.r_[0, np.cumsum(seg)]
    u = np.arange(0, s[-1], step)
    return np.c_[np.interp(u, s, p[:, 0]), np.interp(u, s, p[:, 1])], u, s[-1]


QUADS_Z = {  # quad centres along the orbit (x, z) from the dump
    "Q1": (0, 106.9), "Q2": (0, 157.8), "Q3": (-114.1, 397.5), "Q4": (-140.8, 419.9),
    "Q5": (-182.9, 455.2), "Q6": (-225.1, 490.6), "Q7": (-263.0, 522.4), "Q8": (-573.7, 684.6),
    "Q9": (-621.6, 702.0), "Q10": (-667.8, 718.9), "Q11": (-891.4, 614.5), "Q12": (-919.6, 574.2),
    "Q13": (-1025.1, 224.8), "Q14": (-1025.1, 158.2)}


def body():
    c, u, L = resample(orbit())
    P = np.array([to_px(x, z) for x, z in c])
    # round the tight D2 bend a little for drawing: its 49 px radius is smaller than the body half-width
    from scipy.ndimage import gaussian_filter1d
    P = np.c_[gaussian_filter1d(P[:, 0], 9, mode="nearest"), gaussian_filter1d(P[:, 1], 9, mode="nearest")]
    t = np.gradient(P, axis=0)
    t /= np.hypot(*t.T)[:, None]
    nrm = np.c_[-t[:, 1], t[:, 0]]
    s = u / L
    # width (px): neck -> broad body (D1..D2) -> tapering tail
    w = np.interp(s, [0, 0.06, 0.2, 0.45, 0.62, 0.8, 0.93, 1.0], [70, 92, 120, 122, 108, 64, 24, 6])
    return P, t, nrm, w, s, c


def path_from(points, close=True):
    d = "M" + " L".join(f"{x:.1f},{y:.1f}" for x, y in points)
    return d + (" Z" if close else "")


def smooth_path(points, close=True):
    """Catmull-Rom -> cubic Bezier."""
    p = np.array(points)
    n = len(p)
    out = [f"M{p[0][0]:.1f},{p[0][1]:.1f}"]
    rng = range(n) if close else range(n - 1)
    for i in rng:
        p0, p1, p2, p3 = p[(i - 1) % n], p[i], p[(i + 1) % n], p[(i + 2) % n]
        if not close:
            p0 = p[max(i - 1, 0)]
            p3 = p[min(i + 2, n - 1)]
        c1 = p1 + (p2 - p0) / 6
        c2 = p2 - (p3 - p1) / 6
        out.append(f"C{c1[0]:.1f},{c1[1]:.1f} {c2[0]:.1f},{c2[1]:.1f} {p2[0]:.1f},{p2[1]:.1f}")
    return " ".join(out) + (" Z" if close else "")


def hexagon(cx, cy, r, rot=0):
    return path_from([(cx + r * math.cos(math.radians(60 * k + rot)), cy + r * math.sin(math.radians(60 * k + rot)))
                      for k in range(6)])


def text_path(txt, font_path, size, x, y, spacing=0.0, anchor="middle"):
    f = TTFont(font_path)
    gs = f.getGlyphSet()
    cmap = f.getBestCmap()
    upm = f["head"].unitsPerEm
    sc = size / upm
    hm = f["hmtx"]
    names = [cmap[ord(ch)] for ch in txt]
    adv = [hm[n][0] * sc + spacing for n in names]
    total = sum(adv) - spacing
    cx = x - (total / 2 if anchor == "middle" else 0)
    ds = []
    for n, a in zip(names, adv):
        pen = SVGPathPen(gs)
        gs[n].draw(TransformPen(pen, (sc, 0, 0, -sc, cx, y)))
        ds.append(pen.getCommands())
        cx += a
    return " ".join(ds)


# ------------------------------------------------------------------ build SVG
def main(out):
    P, t, nrm, w, s, c = body()
    left = P + nrm * w[:, None] / 2
    right = P - nrm * w[:, None] / 2
    outline = np.r_[left, right[::-1]]
    # which side is outside the U: away from the U's centre
    ctr = np.array(to_px(-520, 330))
    outer_sign = np.sign(np.sum((P - ctr) * nrm, axis=1))

    el = []
    a = el.append
    a(f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}">')
    a("""<defs>
  <radialGradient id="bg" cx="50%" cy="45%" r="65%">
    <stop offset="0" stop-color="#26385c"/><stop offset="0.7" stop-color="#101827"/><stop offset="1" stop-color="#0a0f19"/>
  </radialGradient>
  <linearGradient id="hide" x1="0" y1="0" x2="1" y2="1">
    <stop offset="0" stop-color="#434957"/><stop offset="0.5" stop-color="#23262e"/><stop offset="1" stop-color="#0f1115"/>
  </linearGradient>
  <linearGradient id="wing" x1="0" y1="0" x2="1" y2="1">
    <stop offset="0" stop-color="#2a2e38"/><stop offset="1" stop-color="#0c0e12"/>
  </linearGradient>
  <radialGradient id="bgo" cx="50%" cy="50%" r="50%">
    <stop offset="0" stop-color="#ffd27a" stop-opacity="0.55"/><stop offset="0.6" stop-color="#f3a63b" stop-opacity="0.18"/>
    <stop offset="1" stop-color="#f3a63b" stop-opacity="0"/>
  </radialGradient>
  <radialGradient id="ember" cx="50%" cy="50%" r="50%">
    <stop offset="0" stop-color="#fff1c2"/><stop offset="0.5" stop-color="#ff9a3c"/><stop offset="1" stop-color="#c2401b" stop-opacity="0"/>
  </radialGradient>
  <linearGradient id="smoke" x1="0" y1="1" x2="0" y2="0">
    <stop offset="0" stop-color="#e8e4dc" stop-opacity="0.85"/><stop offset="1" stop-color="#e8e4dc" stop-opacity="0"/>
  </linearGradient>
  <linearGradient id="gold" x1="0" y1="0" x2="0" y2="1">
    <stop offset="0" stop-color="#f6d58b"/><stop offset="1" stop-color="#c8913a"/>
  </linearGradient>
  <filter id="soft" x="-20%" y="-20%" width="140%" height="140%"><feGaussianBlur stdDeviation="2.2"/></filter>
  <filter id="blur6" x="-50%" y="-50%" width="200%" height="200%"><feGaussianBlur stdDeviation="6"/></filter>
</defs>""")
    a(f'<rect width="{W}" height="{H}" rx="48" fill="url(#bg)"/>')
    # stars
    rng = np.random.default_rng(7)
    for _ in range(70):
        x, y = rng.uniform(30, W - 30), rng.uniform(30, 860)
        a(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{rng.uniform(0.5, 1.6):.2f}" fill="#dfe6f5" '
          f'opacity="{rng.uniform(0.15, 0.6):.2f}"/>')

    nx, ny = to_px(0, 0)
    head_y = ny

    # shadow under the body
    a(f'<path d="{smooth_path(outline[::3])}" fill="#000" opacity="0.35" transform="translate(6,10)" filter="url(#blur6)"/>')

    # hind leg (at D2, outer side) and front leg under the chin: drawn before body
    def leg(i, side, length, ang_off=0.0):
        base = P[i] + side * nrm[i] * w[i] * 0.35
        d = side * nrm[i] * math.sin(ang_off) - t[i] * math.cos(ang_off)
        d = d / np.hypot(*d)
        tip = base + d * length
        perp = np.array([-d[1], d[0]])
        thigh = [base + perp * 20, base + d * length * 0.55 + perp * 16, tip + perp * 10, tip - perp * 10,
                 base + d * length * 0.5 - perp * 14, base - perp * 22]
        a(f'<path d="{smooth_path(thigh)}" fill="#1b1e25" stroke="#66718a" stroke-width="2"/>')
        for k in (-1, 0, 1):
            cb = tip + perp * 7 * k
            ct = cb + d * 13 + perp * 3 * k
            a(f'<path d="M{cb[0] - 3:.1f},{cb[1]:.1f} Q{ct[0]:.1f},{ct[1]:.1f} {ct[0] + 2:.1f},{ct[1] + 2:.1f}" '
              f'stroke="#f1e3c4" stroke-width="2.6" fill="none" stroke-linecap="round"/>')

    iD2 = int(np.argmin(np.hypot(c[:, 0] + 800, c[:, 1] - 735)))

    # body
    a(f'<path d="{smooth_path(outline[::2])}" fill="url(#hide)" stroke="#66718a" stroke-width="3"/>')
    # belly sheen along the inner side
    inner = P - outer_sign[:, None] * nrm * (w[:, None] * 0.28)
    a(f'<path d="{smooth_path(inner[::4], close=False)}" fill="none" stroke="#9aa6bf" stroke-opacity="0.35" '
      f'stroke-width="{6}" stroke-linecap="round" filter="url(#soft)"/>')

    # scale chevrons along the body, brighter bands at the 14 quadrupoles
    qidx = {q: int(np.argmin(np.hypot(c[:, 0] - x, c[:, 1] - z))) for q, (x, z) in QUADS_Z.items()}
    qset = set(qidx.values())
    for i in range(6, len(P) - 6, 5):
        hw = w[i] * 0.42
        back = P[i] - t[i] * hw * 0.35
        p1, p2 = P[i] + nrm[i] * hw, P[i] - nrm[i] * hw
        b1, b2 = back + nrm[i] * hw * 0.5, back - nrm[i] * hw * 0.5
        a(f'<path d="M{p1[0]:.1f},{p1[1]:.1f} Q{b1[0]:.1f},{b1[1]:.1f} {back[0]:.1f},{back[1]:.1f} '
          f'Q{b2[0]:.1f},{b2[1]:.1f} {p2[0]:.1f},{p2[1]:.1f}" fill="none" stroke="#4f586a" stroke-opacity="0.45" '
          f'stroke-width="1.6"/>')
    for q, i in qidx.items():
        for off in (-5, 5):
            j = min(max(i + off // 5, 0), len(P) - 1)
            hw = w[j] * 0.46
            back = P[j] - t[j] * hw * 0.4
            p1, p2 = P[j] + nrm[j] * hw, P[j] - nrm[j] * hw
            b1, b2 = back + nrm[j] * hw * 0.5, back - nrm[j] * hw * 0.5
            a(f'<path d="M{p1[0]:.1f},{p1[1]:.1f} Q{b1[0]:.1f},{b1[1]:.1f} {back[0]:.1f},{back[1]:.1f} '
              f'Q{b2[0]:.1f},{b2[1]:.1f} {p2[0]:.1f},{p2[1]:.1f}" fill="none" stroke="url(#gold)" '
              f'stroke-opacity="0.85" stroke-width="2.4" stroke-linecap="round"/>')

    # folded wings on the back (from just after D1 to Q10), both sides of the spine
    def wing(side, i0, i1, spread):
        idx = np.arange(i0, i1)
        prof = np.sin(np.linspace(0, math.pi, len(idx))) ** 0.7
        edge = P[idx] + side * nrm[idx] * (w[idx, None] * 0.12 + spread * prof[:, None])
        root = P[idx][::-1] + side * nrm[idx][::-1] * 4
        a(f'<path d="{smooth_path(np.r_[edge[::3], root[::3]])}" fill="url(#wing)" stroke="#66718a" '
          f'stroke-width="2" opacity="0.8"/>')
        for f in (0.2, 0.42, 0.66, 0.88):            # finger bones
            k = int(f * (len(idx) - 1))
            r0 = P[idx[0]] + side * nrm[idx[0]] * 6
            a(f'<path d="M{r0[0]:.1f},{r0[1]:.1f} Q{P[idx[k // 2]][0]:.1f},{P[idx[k // 2]][1]:.1f} '
              f'{edge[k][0]:.1f},{edge[k][1]:.1f}" fill="none" stroke="#8792a8" stroke-opacity="0.6" stroke-width="2"/>')
    iW0 = int(np.argmin(np.hypot(c[:, 0] + 60, c[:, 1] - 350)))
    iW1 = int(np.argmin(np.hypot(c[:, 0] + 680, c[:, 1] - 722)))
    wing(outer_sign[iW0], iW0, iW1, 44)
    wing(-outer_sign[iW0], iW0, iW1, 16)

    # spine plates (diamonds) along the centreline, skipping the wing section
    for i in range(14, len(P) - 8, 9):
        if iW0 + 6 < i < iW1 - 6:
            continue
        h = max(w[i] * 0.16, 3)
        f, b = P[i] + t[i] * h * 1.3, P[i] - t[i] * h * 1.3
        l, r = P[i] + nrm[i] * h * 0.6, P[i] - nrm[i] * h * 0.6
        a(f'<path d="{path_from([f, l, b, r])}" fill="#d9b26a" stroke="#4a1a0c" stroke-width="1.2"/>')

    # tail-tip spade = the end detector
    tip, td = P[-1], t[-1]
    tn = np.array([-td[1], td[0]])
    spade = [tip - td * 4, tip + tn * 13 - td * 6, tip + td * 22, tip - tn * 13 - td * 6]
    a(f'<path d="{smooth_path(spade)}" fill="#d9b26a" stroke="#4a1a0c" stroke-width="2"/>')

    # ------------------------------------------------ head (profile, resting, facing upstream)
    hx, hy = nx + 10, head_y + 6                       # head reference just behind the nostril
    HS = 1.75                                          # head scale about the nostril
    bgo = []
    b = bgo.append
    b(f'<circle cx="{nx:.1f}" cy="{ny:.1f}" r="{78 * HS / 1.3:.0f}" fill="url(#bgo)"/>')
    hexes = []
    r = 21.0
    for q in range(-6, 7):
        for rr in range(-6, 7):
            x = nx + r * 1.5 * q
            y = ny + r * math.sqrt(3) * (rr + q / 2)
            dist = math.hypot(x - nx, y - ny)
            if 10 < dist < 140:
                hexes.append((dist, x, y))
    hexes = sorted(hexes)[:30]
    hexes = [h for h in hexes]
    for _, x, y in hexes:
        b(f'<path d="{hexagon(x, y, r * 0.93)}" fill="#f7c66a" fill-opacity="0.10" stroke="#ffcf7a" '
          f'stroke-opacity="0.7" stroke-width="1.3"/>')

    # neck connects the (scaled) head to the body start
    def hp(x, y):
        return nx + HS * (x - nx), ny + HS * (y - ny)
    n1, n2 = hp(hx + 40, hy - 32), hp(hx + 46, hy + 30)
    el.extend(bgo)
    neck = [n1, (P[0][0] + 12, P[0][1] - w[0] / 2), (P[0][0] + 12, P[0][1] + w[0] / 2), n2]
    a(f'<path d="{smooth_path(neck)}" fill="url(#hide)" stroke="#66718a" stroke-width="3"/>')
    a(f'<g transform="translate({nx:.1f},{ny:.1f}) scale({HS}) translate({-nx:.1f},{-ny:.1f})">')

    # ---- jaws: wedge-open mouth, interlocking curved teeth, fangs at the front
    def lip_up(x):                                    # upper lip line (head-local x)
        return 5.0 + 5.0 * (x + 72) / 104
    def lip_lo(x):                                    # lower lip line
        return 19.0 - 6.0 * (x + 68) / 100
    # lower jaw
    jaw = [(hx - 68, hy + lip_lo(-68)), (hx - 30, hy + lip_lo(-30)), (hx + 10, hy + lip_lo(10)),
           (hx + 40, hy + 14), (hx + 56, hy + 18), (hx + 48, hy + 29), (hx + 20, hy + 33), (hx - 20, hy + 32),
           (hx - 50, hy + 29), (hx - 66, hy + 27), (hx - 72, hy + 22)]
    a(f'<path d="{smooth_path(jaw)}" fill="#1b1e25" stroke="#66718a" stroke-width="2.3"/>')
    for x0 in (-50, -30, -10, 10, 30):                # jaw scale plates
        a(f'<path d="M{hx + x0 - 8:.1f},{hy + 26:.1f} Q{hx + x0:.1f},{hy + 31:.1f} {hx + x0 + 9:.1f},{hy + 25:.1f}" '
          f'stroke="#4f586a" stroke-width="1.2" fill="none"/>')
    # mouth interior with ember glow
    xs = np.linspace(-70, 34, 14)
    mouth = [(hx + x, hy + lip_up(x)) for x in xs] + [(hx + x, hy + lip_lo(x)) for x in xs[::-1]]
    a(f'<path d="{path_from(mouth)}" fill="#1a0504"/>')
    a(f'<ellipse cx="{hx - 22:.1f}" cy="{hy + 12:.1f}" rx="40" ry="5" fill="url(#ember)" opacity="0.95"/>')
    # incoming beam, from the left edge straight into the open mouth (drawn under the teeth)
    by_ = hy + 12
    bx0 = nx + (40 - nx) / HS                        # screen x = 40 in head-local coordinates
    a(f'<line x1="{bx0:.1f}" y1="{by_:.1f}" x2="{hx - 30:.1f}" y2="{by_:.1f}" stroke="#7fd3ff" '
      f'stroke-width="{2.2 / HS:.2f}" stroke-dasharray="{2 / HS:.2f} {7 / HS:.2f}" stroke-linecap="round" opacity="0.75"/>')
    a(f'<line x1="{hx - 76:.1f}" y1="{by_:.1f}" x2="{hx - 30:.1f}" y2="{by_:.1f}" stroke="#bfeaff" '
      f'stroke-width="{3 / HS:.2f}" stroke-linecap="round" opacity="0.55" filter="url(#soft)"/>')

    def tooth(x, y, length, width, down):
        sgn = 1 if down else -1
        tip = (x + 1.6, y + sgn * length)            # curved slightly backward (toward the throat)
        c = (x - width * 0.2, y + sgn * length * 0.6)
        a(f'<path d="M{x - width:.1f},{y:.1f} Q{c[0]:.1f},{c[1]:.1f} {tip[0]:.1f},{tip[1]:.1f} '
          f'Q{x + width * 0.4:.1f},{y + sgn * length * 0.4:.1f} {x + width:.1f},{y:.1f} Z" fill="#ece3cf" '
          f'stroke="#7d6e52" stroke-width="0.6"/>')
    up_x = np.linspace(-68, 28, 16)
    for k, x in enumerate(up_x):
        L = 9.5 if k in (1, 3) else (6.5 if k < 6 else 4.8 - 0.12 * k)
        tooth(hx + x, hy + lip_up(x) - 0.5, L, 1.9 if k in (1, 3) else 1.5, True)
    lo_x = np.linspace(-64, 26, 13) + 3.5           # offset: lower teeth sit between the upper ones
    for k, x in enumerate(lo_x):
        L = 8.0 if k == 1 else (5.5 if k < 5 else 4.2 - 0.1 * k)
        tooth(hx + x, hy + lip_lo(x) + 0.5, L, 1.6 if k == 1 else 1.4, False)

    # ---- upper head: hooked snout, nasal ridge, heavy brow
    skull = [(hx - 76, hy + 5), (hx - 76, hy - 3), (hx - 66, hy - 13), (hx - 46, hy - 19), (hx - 22, hy - 21),
             (hx - 6, hy - 27), (hx + 12, hy - 36), (hx + 40, hy - 42), (hx + 62, hy - 28), (hx + 62, hy - 6),
             (hx + 46, hy + 8), (hx + 34, hy + lip_up(34)), (hx, hy + lip_up(0)), (hx - 40, hy + lip_up(-40)),
             (hx - 66, hy + lip_up(-66)), (hx - 72, hy + 9)]
    a(f'<path d="{smooth_path(skull)}" fill="url(#hide)" stroke="#66718a" stroke-width="2.6"/>')
    # jagged upper lip edge
    jag = []
    for x in np.linspace(-66, 34, 21):
        jag.append((hx + x, hy + lip_up(x) - (1.6 if int((x + 66) / 5) % 2 else 0)))
    a(f'<path d="{path_from(jag, close=False)}" stroke="#66718a" stroke-width="1.3" fill="none"/>')
    # snout and cheek scales
    for x0, y0, r0 in ((-58, -6, 5), (-46, -10, 5.5), (-34, -12, 6), (-22, -14, 6), (-30, -2, 6), (-16, -4, 6.5),
                       (-2, -6, 7), (12, -8, 7), (4, 2, 7), (20, 1, 7.5), (36, -2, 7.5), (30, -16, 7)):
        a(f'<path d="M{hx + x0 - r0:.1f},{hy + y0:.1f} Q{hx + x0:.1f},{hy + y0 + r0 * 0.9:.1f} {hx + x0 + r0:.1f},{hy + y0:.1f}" '
          f'stroke="#4f586a" stroke-width="1.1" fill="none"/>')
    # horns
    for dx, dy, L, bend in ((44, -40, 66, 22), (36, -35, 52, 32)):
        bx, by = hx + dx, hy + dy
        a(f'<path d="M{bx - 7:.1f},{by + 2:.1f} Q{bx + L * 0.5:.1f},{by - bend:.1f} {bx + L:.1f},{by - bend * 0.6:.1f} '
          f'Q{bx + L * 0.45:.1f},{by - bend * 0.15:.1f} {bx + 8:.1f},{by + 6:.1f} Z" fill="url(#gold)" '
          f'stroke="#4a1a0c" stroke-width="1.8"/>')
    # frill spikes behind the jaw
    for k in range(5):
        bx, by = hx + 50 + k * 5, hy - 10 + k * 8
        a(f'<path d="M{bx:.1f},{by:.1f} L{bx + 24 - k * 2:.1f},{by + 1:.1f} L{bx + 2:.1f},{by + 7:.1f} Z" fill="#d9b26a" '
          f'stroke="#4a1a0c" stroke-width="1.2"/>')
    # ---- closed eye: heavy lid under an overhanging, spiked brow ridge; ember light at the seam
    ex, ey = hx + 20, hy - 22
    a(f'<path d="M{ex - 14:.1f},{ey + 1:.1f} Q{ex - 2:.1f},{ey - 8:.1f} {ex + 13:.1f},{ey - 3:.1f} '
      f'Q{ex + 2:.1f},{ey + 6:.1f} {ex - 14:.1f},{ey + 1:.1f} Z" fill="#0b0c10" stroke="#66718a" stroke-width="1.1"/>')
    a(f'<path d="M{ex - 13:.1f},{ey + 1:.1f} Q{ex:.1f},{ey + 1.5:.1f} {ex + 12:.1f},{ey - 2.5:.1f}" '
      f'stroke="#ff9a3c" stroke-opacity="0.75" stroke-width="1.1" fill="none"/>')
    a(f'<path d="M{ex - 13:.1f},{ey + 0.5:.1f} Q{ex - 1:.1f},{ey - 4:.1f} {ex + 12:.1f},{ey - 3:.1f}" '
      f'stroke="#8792a8" stroke-width="1.2" fill="none"/>')           # upper lid fold
    brow = [(ex - 22, ey - 4), (ex - 8, ey - 13), (ex + 8, ey - 15), (ex + 24, ey - 12), (ex + 20, ey - 7),
            (ex + 4, ey - 8), (ex - 10, ey - 6)]
    a(f'<path d="{smooth_path(brow)}" fill="#23262e" stroke="#66718a" stroke-width="1.6"/>')
    for k, (bx, by) in enumerate(((ex - 6, ey - 12), (ex + 6, ey - 14), (ex + 17, ey - 13))):
        a(f'<path d="M{bx - 3:.1f},{by + 1:.1f} L{bx + 2:.1f},{by - 6 - k:.1f} L{bx + 4:.1f},{by + 1:.1f} Z" '
          f'fill="#d9b26a" stroke="#4a1a0c" stroke-width="0.8"/>')
    for k in range(2):                                   # creases under the eye
        a(f'<path d="M{ex - 10 + k * 4:.1f},{ey + 6 + k * 4:.1f} Q{ex + 1 + k * 3:.1f},{ey + 10 + k * 4:.1f} '
          f'{ex + 12 + k * 2:.1f},{ey + 4 + k * 4:.1f}" stroke="#4f586a" stroke-width="1.1" fill="none"/>')
    # nostril (= the gas target) with a faint ember
    a(f'<circle cx="{nx:.1f}" cy="{ny:.1f}" r="7" fill="url(#ember)" opacity="0.8"/>')
    a(f'<path d="M{nx - 7:.1f},{ny + 1.5:.1f} Q{nx - 1:.1f},{ny - 4.5:.1f} {nx + 6:.1f},{ny - 1.5:.1f} '
      f'Q{nx + 1:.1f},{ny + 2.5:.1f} {nx - 7:.1f},{ny + 1.5:.1f} Z" fill="#120404" stroke="#66718a" stroke-width="1.1"/>')
    a(f'<path d="M{nx - 4:.1f},{ny + 0.6:.1f} Q{nx:.1f},{ny - 2:.1f} {nx + 3.5:.1f},{ny - 1:.1f}" stroke="#ff9a3c" '
      f'stroke-width="1.3" fill="none" stroke-linecap="round"/>')
    a(f'<path d="M{nx - 9:.1f},{ny - 4:.1f} Q{nx - 1:.1f},{ny - 10:.1f} {nx + 9:.1f},{ny - 5:.1f}" stroke="#4f586a" '
      f'stroke-width="1.2" fill="none"/>')                              # nasal ridge

    a("</g>")
    # smoke rising from the nostril
    for k, (amp, h, sw, ph) in enumerate(((20, 250, 12, 0.0), (14, 200, 8, 1.7), (9, 150, 5, 3.1))):
        ys = np.linspace(ny - 10, ny - 10 - h, 60)
        xs = nx - 2 + k * 3 + amp * np.sin((ys - ny) / 52 + ph) * np.linspace(0.2, 1.6, 60) + np.linspace(0, 25, 60)
        d = "M" + " L".join(f"{x:.1f},{y:.1f}" for x, y in zip(xs, ys))
        a(f'<path d="{d}" fill="none" stroke="url(#smoke)" stroke-width="{sw}" stroke-linecap="round" '
          f'opacity="{0.75 - 0.15 * k:.2f}" filter="url(#soft)"/>')

    # front paw resting under the chin (head scale)
    a(f'<g transform="translate({nx:.1f},{ny:.1f}) scale({HS}) translate({-nx:.1f},{-ny:.1f})">')
    px_, py_ = hx + 14, hy + 42
    fore = [(px_ + 70, py_ - 26), (px_ + 30, py_ - 10), (px_ - 8, py_ - 4), (px_ - 26, py_ + 2),
            (px_ - 30, py_ + 12), (px_ - 16, py_ + 17), (px_ + 30, py_ + 14), (px_ + 74, py_ + 4)]
    a(f'<path d="{smooth_path(fore)}" fill="#1b1e25" stroke="#66718a" stroke-width="2.2"/>')
    for k in range(3):
        cx_, cy_ = px_ - 24 + k * 1.5, py_ + 2 + k * 6
        a(f'<path d="M{cx_ + 2:.1f},{cy_:.1f} Q{cx_ - 9:.1f},{cy_ - 1:.1f} {cx_ - 10:.1f},{cy_ + 6:.1f}" '
          f'stroke="#f1e3c4" stroke-width="2.4" fill="none" stroke-linecap="round"/>')
    a("</g>")

    # ------------------------------------------------ title
    font_b = "/usr/share/fonts/truetype/ebgaramond/EBGaramond12-Bold.ttf"
    font_r = "/usr/share/fonts/truetype/ebgaramond/EBGaramond12-Regular.ttf"
    a(f'<path d="{text_path("ANCALAGON", font_b, 92, W / 2, 965, spacing=10)}" fill="url(#gold)" '
      f'stroke="#4a1a0c" stroke-width="1.2"/>')
    a(f'<path d="{text_path("Geant4 simulation of the DRAGON recoil separator", font_r, 25, W / 2, 1010, spacing=0.6)}" '
      f'fill="#c9d3e6" opacity="0.85"/>')
    a("</svg>")
    open(out, "w").write("\n".join(el))


if __name__ == "__main__":
    main(sys.argv[1])
