#!/usr/bin/env python3
"""
digitize_no_plot.py
===================
Digitise the scatter points of a raster log(N/O) vs 12+log(O/H) figure,
separate them by marker symbol + colour, and measure their error bars.

Usage
-----
    python digitize_no_plot.py Figure-1.pdf              # or a .png/.jpg
    python digitize_no_plot.py Figure-1.pdf --outdir out --debug

Outputs (in --outdir)
---------------------
    points_all.csv           every detected point, one row each
    points_<class>.csv       one file per class
    overlay.png              the figure with every detection drawn on top
    reconstruction.png       the extracted catalogue re-plotted with matplotlib

How it works
------------
1.  The raster is pulled out of the PDF at native resolution (falls back to
    rendering at 300 dpi if the PDF has no single embedded image).
2.  The axes frame is found as the longest dark horizontal/vertical lines;
    the inward tick marks are detected along the bottom and left spines and
    matched (in order) to X_TICKS / Y_TICKS below -> linear pixel->data map.
3.  Each class is isolated with a colour rule, cleaned with morphology,
    split into connected components; blobs that are clearly several touching
    markers (area >> single-marker area, low solidity) are split with k-means.
4.  Shape features separate classes that share a colour
    (Pilyugin circles vs Berg diamonds; JADES diamonds vs upper-limit triangles).
5.  Error bars are traced outward from each marker along its centre
    row/column in the error-bar colour mask, bridging short gaps where the bar
    is hidden behind other symbols.

Everything figure-specific lives in the CONFIG block - edit that for a
different figure.
"""

import argparse
import io
import os
import sys

import numpy as np
import pandas as pd
from PIL import Image
from scipy import ndimage as ndi
from skimage import measure
from sklearn.cluster import KMeans

# =============================================================================
# CONFIG  (everything specific to this figure)
# =============================================================================
X_TICKS = [7.25, 7.50, 7.75, 8.00, 8.25, 8.50, 8.75, 9.00]          # left->right
Y_TICKS = [0.25, 0.00, -0.25, -0.50, -0.75, -1.00, -1.25, -1.50, -1.75]  # top->bottom

# Regions (data coords: xmin, xmax, ymin, ymax) to ignore: in-axes legend + inset box
EXCLUDE_DATA_BOXES = [
    (7.05, 8.05, 0.03, 0.32),     # top-left legend (diamond + bar)
    (8.55, 9.05, -0.17, 0.32),    # "systematic uncertainty" inset box
]

# Reference colours (RGB) measured from the figure
C_BLUE      = (35, 145, 208)    # JADES diamonds, upper-limit triangles, their stems
C_BINS      = (103, 105, 240)   # JADES binned horizontal bars
C_HEX       = (195, 121, 103)   # N III] & N IV] emitters
C_ORANGE    = (230, 185, 50)    # DESI high N/O crosses
C_ERRBAR    = (207, 220, 225)   # light-blue error bars

# Colour tolerances (Euclidean RGB distance)
TOL_BLUE, TOL_BINS, TOL_HEX, TOL_ORANGE, TOL_ERR = 55, 50, 48, 70, 32

# DESI cross detector
X_SIZE_PX = 13         # diagonal length of a cross, px
X_MIN_SCORE = 0.5      # fraction of both diagonals that must be visible

# Error-bar tracing
STEM_MIN = 15          # px; minimum upper-limit arrow stem
XBAR_MIN = 12          # px; minimum total x-bar length on an upper-limit marker
ERR_MAX_GAP = 3        # px of plain background that ends a bar
ERR_MAX_OCCLUDED = 30  # px of bar hidden behind other symbols that may be bridged
ERR_MIN_LEN = 3       # px; shorter than this -> treated as "no error bar"

# =============================================================================
# Image loading
# =============================================================================

def load_image(path):
    """Return an RGB uint8 array. For PDFs, prefer the embedded raster."""
    if not path.lower().endswith(".pdf"):
        return np.array(Image.open(path).convert("RGB"))

    # 1) try pypdf embedded images (native resolution, no resampling)
    try:
        from pypdf import PdfReader
        page = PdfReader(path).pages[0]
        imgs = list(page.images)
        if imgs:
            big = max(imgs, key=lambda im: len(im.data))
            return np.array(Image.open(io.BytesIO(big.data)).convert("RGB"))
    except Exception as e:  # noqa: BLE001
        print(f"[load] pypdf image extraction failed ({e}); rendering instead")

    # 2) fall back to rendering
    from pdf2image import convert_from_path
    return np.array(convert_from_path(path, dpi=300, first_page=1, last_page=1)[0].convert("RGB"))


def color_mask(img, ref, tol):
    d = np.sqrt(((img.astype(float) - np.array(ref, float)) ** 2).sum(-1))
    return d < tol


# =============================================================================
# Axis calibration
# =============================================================================

def find_frame(img):
    dark = img.sum(-1) < 250
    H, W = dark.shape
    rows, cols = dark.sum(1), dark.sum(0)
    top = int(np.argmax(rows[: H // 2]))
    bottom = H // 2 + int(np.argmax(rows[H // 2:]))
    left = int(np.argmax(cols[: W // 2]))
    right = W // 2 + int(np.argmax(cols[W // 2:]))
    # frame lines can be 2 px thick: move to the innermost dark line
    while dark[(top + bottom) // 2, left + 1] and left + 1 < right:
        left += 1
    while dark[(top + bottom) // 2, right - 1] and right - 1 > left:
        right -= 1
    while dark[top + 1, (left + right) // 2] and top + 1 < bottom:
        top += 1
    while dark[bottom - 1, (left + right) // 2] and bottom - 1 > top:
        bottom -= 1
    return top, bottom, left, right


def _tick_positions(profile, min_sep=8):
    """Centres of runs where profile is True, merged if closer than min_sep."""
    idx = np.where(profile)[0]
    if idx.size == 0:
        return []
    groups, cur = [], [idx[0]]
    for i in idx[1:]:
        if i - cur[-1] <= 2:
            cur.append(i)
        else:
            groups.append(cur)
            cur = [i]
    groups.append(cur)
    cents = [float(np.mean(g)) for g in groups]
    out = []
    for c in cents:
        if out and c - out[-1] < min_sep:
            continue
        out.append(c)
    return out


def calibrate(img, frame, debug=False):
    top, bottom, left, right = frame
    dark = img.sum(-1) < 300
    L = 4  # a tick must be dark on >= L of the first 5 px inside the spine
    # x ticks: inward from bottom spine
    strip = dark[bottom - 6: bottom - 1, left + 3: right - 2]
    xt = [p + left + 3 for p in _tick_positions(strip.sum(0) >= L)]
    # y ticks: inward from left spine
    strip = dark[top + 2: bottom - 2, left + 1: left + 6]
    yt = [p + top + 2 for p in _tick_positions(strip.sum(1) >= L)]
    if debug:
        print(f"[calib] x tick px: {np.round(xt, 1)}")
        print(f"[calib] y tick px: {np.round(yt, 1)}")
    if len(xt) != len(X_TICKS) or len(yt) != len(Y_TICKS):
        sys.exit(f"Tick detection mismatch: found {len(xt)} x / {len(yt)} y ticks, "
                 f"expected {len(X_TICKS)} / {len(Y_TICKS)}. Edit X_TICKS/Y_TICKS.")
    ax, bx = np.polyfit(xt, X_TICKS, 1)
    ay, by = np.polyfit(yt, Y_TICKS, 1)
    rx = np.std(np.polyval([ax, bx], xt) - X_TICKS)
    ry = np.std(np.polyval([ay, by], yt) - Y_TICKS)
    print(f"[calib] x: {1/ax:.2f} px/dex  (rms {rx:.4f})   y: {1/abs(ay):.2f} px/dex  (rms {ry:.4f})")
    return (ax, bx, ay, by)


class Axes:
    def __init__(self, cal, frame):
        self.ax, self.bx, self.ay, self.by = cal
        self.frame = frame

    def x(self, px):
        return self.ax * np.asarray(px, float) + self.bx

    def y(self, py):
        return self.ay * np.asarray(py, float) + self.by

    def px(self, x):
        return (np.asarray(x, float) - self.bx) / self.ax

    def py(self, y):
        return (np.asarray(y, float) - self.by) / self.ay

    def plot_mask(self, shape):
        top, bottom, left, right = self.frame
        m = np.zeros(shape, bool)
        m[top + 2: bottom - 1, left + 2: right - 1] = True
        for x0, x1, y0, y1 in EXCLUDE_DATA_BOXES:
            c0, c1 = sorted([int(self.px(x0)), int(self.px(x1))])
            r0, r1 = sorted([int(self.py(y0)), int(self.py(y1))])
            m[max(r0, 0): r1 + 1, max(c0, 0): c1 + 1] = False
        return m


# =============================================================================
# Blob utilities
# =============================================================================

def blobs(mask, min_area):
    lab = measure.label(mask, connectivity=2)
    return [r for r in measure.regionprops(lab) if r.area >= min_area]


def bbox_center(coords):
    """matplotlib centres a marker's *bounding box* on the data point."""
    r0, c0 = coords.min(0)
    r1, c1 = coords.max(0)
    return (c0 + c1) / 2.0, (r0 + r1) / 2.0, (c1 - c0 + 1), (r1 - r0 + 1)


def split_blob(region, single_area, solidity_cut=0.9, ratio_cut=1.55):
    """Return list of coordinate arrays, one per marker in the blob."""
    n = region.area / single_area
    if region.solidity >= solidity_cut and n < ratio_cut:
        return [region.coords], False
    k = max(1, int(round(n)))
    if k == 1:
        return [region.coords], region.solidity < solidity_cut
    km = KMeans(k, n_init=10, random_state=0).fit(region.coords.astype(float))
    return [region.coords[km.labels_ == i] for i in range(k)], True


def typical_area(regions, lo=0.25, hi=0.75):
    a = np.sort([r.area for r in regions if r.solidity > 0.9])
    if a.size == 0:
        a = np.sort([r.area for r in regions])
    return float(np.median(a[int(lo * len(a)): max(int(hi * len(a)), 1)]))


def row_widths(coords):
    """Width of the shape at 25 % and 75 % of its height (for v-triangle vs diamond)."""
    r0, r1 = coords[:, 0].min(), coords[:, 0].max()
    h = r1 - r0
    def w(f):
        r = int(round(r0 + f * h))
        c = coords[np.abs(coords[:, 0] - r) <= 0][:, 1]
        return (c.max() - c.min() + 1) if c.size else 0
    return w(0.25), w(0.75)


def tip_ratio(coords):
    """Mean width of the rows at 20 % and 80 % of the height, over max width."""
    r0, r1 = coords[:, 0].min(), coords[:, 0].max()
    wmax = coords[:, 1].max() - coords[:, 1].min() + 1
    ws = []
    for f in (0.2, 0.8):
        r = int(round(r0 + f * (r1 - r0)))
        cc = coords[coords[:, 0] == r][:, 1]
        ws.append(cc.max() - cc.min() + 1 if cc.size else 0)
    return float(np.mean(ws)) / wmax


# =============================================================================
# Error-bar tracing
# =============================================================================

def trace(err, x, y, dx, dy, start, max_len, band=1, bg=None):
    """Walk from (x,y) in direction (dx,dy), starting `start` px away (just
    outside the marker).  Returns the distance (px) to the far end of the
    error bar, or 0 if there is no bar.

    Where the bar is hidden behind another symbol the pixels are coloured but
    not bar-coloured: up to ERR_MAX_OCCLUDED such px are bridged.  A run of
    plain background (> ERR_MAX_GAP px) ends the bar."""
    H, W = err.shape
    last, bg_gap, occ_gap, hits = -1, 0, 0, 0
    for s in range(start, max_len):
        xi, yi = int(round(x + dx * s)), int(round(y + dy * s))
        if not (0 <= xi < W and 0 <= yi < H):
            break
        if dx == 0:
            sl = (yi, slice(max(xi - band, 0), xi + band + 1))
        else:
            sl = (slice(max(yi - band, 0), yi + band + 1), xi)
        if err[sl].any():
            if last < 0 and s - start > ERR_MAX_GAP:
                return 0              # first bar pixel too far from the marker
            last, bg_gap, occ_gap = s, 0, 0
            hits += 1
        elif bg is not None and not bg[sl].all():
            occ_gap += 1              # something drawn on top of the bar
            if occ_gap > ERR_MAX_OCCLUDED:
                break
        else:
            bg_gap += 1
            if bg_gap > ERR_MAX_GAP:
                break
    if last < 0 or last - start < ERR_MIN_LEN:
        return 0
    if hits < 0.5 * (last - start + 1):  # mostly hidden -> not trustworthy
        return 0
    return last


def measure_errors(err, xc, yc, w, h, max_len=400, vertical=True, horizontal=True, pad=3,
                   bg=None, band=1):
    out = dict(up=0, down=0, left=0, right=0)
    if vertical:
        out["up"] = trace(err, xc, yc, 0, -1, int(h / 2) + pad, max_len, band, bg)
        out["down"] = trace(err, xc, yc, 0, 1, int(h / 2) + pad, max_len, band, bg)
    if horizontal:
        out["left"] = trace(err, xc, yc, -1, 0, int(w / 2) + pad, max_len, band, bg)
        out["right"] = trace(err, xc, yc, 1, 0, int(w / 2) + pad, max_len, band, bg)
    return out


# =============================================================================
# Main extraction
# =============================================================================

def extract(img, A, debug=False):
    H, W, _ = img.shape
    inplot = A.plot_mask((H, W))
    f = img.astype(int)
    R, G, B = f[..., 0], f[..., 1], f[..., 2]

    err = color_mask(img, C_ERRBAR, TOL_ERR) & (B > R + 8) & (G > R + 6) & inplot
    # background = near-white, or the light-grey dotted reference lines
    bg = ((f.min(-1) > 236) | ((np.ptp(f, -1) < 14) & (f.mean(-1) > 120))) & ~err
    rows = []

    def add(cls, xc, yc, w, h, area, flags="", errs=None, **extra):
        e = errs or dict(up=0, down=0, left=0, right=0)
        x, y = float(A.x(xc)), float(A.y(yc))
        row = dict(
            cls=cls, x=x, y=y,
            xerr_lo=x - float(A.x(xc - e["left"])) if e["left"] else np.nan,
            xerr_hi=float(A.x(xc + e["right"])) - x if e["right"] else np.nan,
            yerr_lo=y - float(A.y(yc + e["down"])) if e["down"] else np.nan,
            yerr_hi=float(A.y(yc - e["up"])) - y if e["up"] else np.nan,
            upper_limit=False,
            px=round(xc, 1), py=round(yc, 1), w_px=w, h_px=h, area_px=int(area),
            flags=flags,
        )
        row.update(extra)
        rows.append(row)

    # ---------------------------------------------------------------- blue
    blue_raw = color_mask(img, C_BLUE, TOL_BLUE) & inplot
    blue = ndi.binary_opening(blue_raw, structure=np.ones((5, 5)))  # drop 2-3 px stems
    regs = blobs(blue, 12)
    big = [r for r in regs if r.area > 150]
    small = [r for r in regs if r.area <= 150]
    a_dia = typical_area(big) if big else 290.0
    a_tri = typical_area(small) if small else 52.0
    if debug:
        print(f"[blue] typical diamond area {a_dia:.0f}, triangle area {a_tri:.0f}")

    for r in big:
        parts, merged = split_blob(r, a_dia)
        for c in parts:
            xc, yc, w, h = bbox_center(c)
            e = measure_errors(err, xc, yc, w, h, bg=bg, band=2)
            add("JADES_Te", xc, yc, w, h, len(c), "split" if merged else "", e)

    tris = []
    for r in small:
        parts, merged = split_blob(r, a_tri)
        for c in parts:
            if len(c) < 0.35 * a_tri:
                continue   # fragment (e.g. triangle mostly hidden) -> skip
            xc, yc, w, h = bbox_center(c)
            w25, w75 = row_widths(c)
            tris.append(dict(xc=xc, yc=yc, yc0=yc, w=w, h=h, area=len(c), merged=merged,
                             pointing_down=w25 > w75))

    # Upper limits are drawn as: 'v' marker at the limit value, a light-blue
    # x-error bar through it, and a stem running DOWN to an arrow-head ('v'
    # shaped too).  So a data marker has a stem below its tip; an arrow-head has
    # the stem arriving from above.
    stem = err | blue_raw
    for t in tris:
        xc, yc, w, h = t["xc"], t["yc"], t["w"], t["h"]
        down = trace(stem, xc, yc, 0, 1, int(h / 2) + 1, 300, 1, bg)
        up = trace(stem, xc, yc - h / 2 + 1, 0, -1, 2, 300, 1, bg)
        # x-error bar: may sit a couple of px off the bbox centre; try nearby
        # rows and keep the longest (closest to centre among near-ties).
        cands = []
        for dy in range(-3, 4):
            e_ = measure_errors(err, xc, yc + dy, w, h, vertical=False, pad=2, bg=bg)
            cands.append((e_["left"] + e_["right"], abs(dy), dy, e_))
        top = max(c[0] for c in cands)
        best = min((c for c in cands if c[0] >= 0.8 * top), key=lambda c: c[1]) if top else cands[3]
        has_xbar = top > 0
        t["is_marker"] = (down >= STEM_MIN and down > up) or (top >= XBAR_MIN and up < STEM_MIN)
        if debug:
            print(f"[tri] px=({xc:.0f},{yc:.0f}) down={down} up={up} xbar={top} -> {'marker' if t['is_marker'] else 'head'}")
        if t["is_marker"] and has_xbar:
            t["yc"] = yc + best[2]          # bar row = the limit value
        best = (0, 0, best[3] if t["is_marker"] else dict(up=0, down=0, left=0, right=0))
        t["e"] = best[2]

    markers = [t for t in tris if t["is_marker"]]
    heads = [t for t in tris if not t["is_marker"]]
    for m in markers:
        # find its arrow-head: below, same column
        cand = [hd for hd in heads if abs(hd["xc"] - m["xc"]) < 4 and hd["yc"] > m["yc0"]]
        hd = min(cand, key=lambda q: q["yc"]) if cand else None
        flags = ";".join(f for f, on in [("split", m["merged"]),
                                        ("no_arrowhead_found", hd is None)] if on)
        add("JADES_upper_limit", m["xc"], m["yc"], m["w"], m["h"], m["area"], flags, m["e"],
            arrow_tip_y=float(A.y(hd["yc"] + hd["h"] / 2)) if hd else np.nan)
        rows[-1]["upper_limit"] = True
    used = set()
    for m in markers:
        for hd in heads:
            if abs(hd["xc"] - m["xc"]) < 4 and hd["yc"] > m["yc0"]:
                used.add(id(hd))
    for hd in heads:
        if id(hd) not in used:
            add("JADES_unpaired_triangle", hd["xc"], hd["yc"], hd["w"], hd["h"], hd["area"],
                "check_by_eye")

    # ---------------------------------------------------------------- binned bars
    bins = ndi.binary_opening(color_mask(img, C_BINS, TOL_BINS) & inplot, np.ones((3, 3)))
    for r in blobs(bins, 60):
        xc, yc, w, h = bbox_center(r.coords)
        add("JADES_binned", xc, yc, w, h, r.area,
            x_lo=float(A.x(r.coords[:, 1].min())), x_hi=float(A.x(r.coords[:, 1].max())))

    # ---------------------------------------------------------------- hexagons
    hexm = ndi.binary_opening(color_mask(img, C_HEX, TOL_HEX) & inplot, np.ones((3, 3)))
    hexm = ndi.binary_fill_holes(hexm)
    hregs = blobs(hexm, 60)
    if hregs:
        a_hex = typical_area(hregs)
        for r in hregs:
            parts, merged = split_blob(r, a_hex)
            for c in parts:
                xc, yc, w, h = bbox_center(c)
                add("NIII_NIV_emitter", xc, yc, w, h, len(c), "split" if merged else "")

    # ---------------------------------------------------------------- DESI crosses
    # Crosses overlap a lot, so blobs are useless. Instead score every pixel by
    # how much orange lies along BOTH diagonals through it (an 'x' detector):
    # score = min(cover(diag), cover(anti-diag)), 1.0 for an unobstructed cross.
    om = (R - B > 70) & (G - B > 50) & (R > 170) & inplot
    L = X_SIZE_PX
    k1 = ndi.binary_dilation(np.eye(L, dtype=bool), np.ones((1, 2))).astype(float)
    k2 = np.fliplr(k1)
    omf = om.astype(float)
    sc = np.minimum(ndi.convolve(omf, k1, mode="constant") / k1.sum(),
                    ndi.convolve(omf, k2, mode="constant") / k2.sum())
    peak = (sc == ndi.maximum_filter(sc, size=5)) & (sc >= X_MIN_SCORE)
    # merge plateau / adjacent peaks
    plab, npk = ndi.label(ndi.binary_dilation(peak, np.ones((5, 5))))
    for i in range(1, npk + 1):
        ys, xs = np.where((plab == i) & peak)
        best = np.argmax(sc[ys, xs])
        top = sc[ys, xs][best]
        sel = sc[ys, xs] >= top - 1e-6
        xc, yc = xs[sel].mean(), ys[sel].mean()
        add("DESI_highNO", xc, yc, L, L, int(om[int(yc) - L // 2:int(yc) + L // 2 + 1,
                                                 int(xc) - L // 2:int(xc) + L // 2 + 1].sum()),
            "" if top >= 0.85 else "partial_or_blended", x_score=round(float(top), 2))

    # ---------------------------------------------------------------- greens
    green = (G - R > 18) & (G - B > 6) & (G > 140) & (R + G + B < 650) & inplot
    sat = G - R
    classy = green & (sat > 68)
    pale = green & ~classy

    # CLASSY squares
    cm = ndi.binary_opening(classy, np.ones((3, 3)))
    cregs = blobs(cm, 40)
    if cregs:
        a_sq = typical_area(cregs)
        for r in cregs:
            parts, merged = split_blob(r, a_sq)
            for c in parts:
                xc, yc, w, h = bbox_center(c)
                add("CLASSY", xc, yc, w, h, len(c), "split" if merged else "")

    # Pilyugin circles + Berg diamonds (same colour, distinguish by shape).
    # Pixels covered by a CLASSY square on top are restored so that a circle
    # partially behind a square is still one blob.
    pm = ndi.binary_opening(pale | (classy & ~cm), np.ones((3, 3)))
    pregs = blobs(pm, 25)
    if pregs:
        # single-marker area: circles dominate the count
        a_circ = typical_area(pregs, 0.2, 0.6)
        for r in pregs:
            parts, merged = split_blob(r, a_circ, solidity_cut=0.88, ratio_cut=1.6)
            for c in parts:
                xc, yc, w, h = bbox_center(c)
                aspect = h / max(w, 1)
                tip = tip_ratio(c)          # ~0.4 diamond, ~0.75 circle
                is_diamond = (aspect > 1.3 and h >= 11) or (tip < 0.5 and aspect > 1.15)
                cls = "Berg2020_HII" if is_diamond else "Pilyugin2012_HII"
                flg = ["split"] if merged else []
                if max(w, h) < 7:
                    flg.append("partial_marker")
                elif 1.1 < aspect < 1.35 and h < 11:
                    flg.append("shape_ambiguous")
                add(cls, xc, yc, w, h, len(c), ";".join(flg))

    df = pd.DataFrame(rows)

    # ---------------------------------------------------------------- QA flags
    top, bottom, left, right = A.frame
    def addflag(i, f):
        cur = df.at[i, "flags"]
        df.at[i, "flags"] = f if not isinstance(cur, str) or not cur else cur + ";" + f
    jt = df.index[df.cls == "JADES_Te"]
    for i in jt:
        for j in jt:
            if i != j and abs(df.at[i, "px"] - df.at[j, "px"]) < 5:
                addflag(i, "errbar_shares_column")   # bars of two points may be confused
                break
        if np.isfinite(df.at[i, "yerr_lo"]) and \
           A.py(df.at[i, "y"] - df.at[i, "yerr_lo"]) > bottom - 4:
            addflag(i, "yerr_lo_clipped_by_axis")
    order = ["cls", "x", "y", "xerr_lo", "xerr_hi", "yerr_lo", "yerr_hi", "upper_limit",
             "arrow_tip_y", "x_lo", "x_hi", "x_score", "px", "py", "w_px", "h_px", "area_px", "flags"]
    for c in order:
        if c not in df:
            df[c] = np.nan
    return df[order].sort_values(["cls", "x"]).reset_index(drop=True)


# =============================================================================
# Diagnostics
# =============================================================================

STYLE = {
    "JADES_Te":               dict(marker="D", color="#2394d0", s=60, zorder=6),
    "JADES_upper_limit":      dict(marker="v", color="#2394d0", s=30, zorder=5),
    "JADES_unpaired_triangle": dict(marker="v", color="red", s=30, zorder=5),
    "JADES_binned":           dict(marker="_", color="#6769f0", s=200, zorder=4),
    "NIII_NIV_emitter":       dict(marker="h", color="#c3796b", s=80, zorder=4),
    "DESI_highNO":            dict(marker="x", color="#d4a017", s=40, zorder=3),
    "CLASSY":                 dict(marker="s", color="#8ae5a8", s=30, zorder=2),
    "Pilyugin2012_HII":       dict(marker="o", color="#8fbf9f", s=15, zorder=1),
    "Berg2020_HII":           dict(marker="d", color="#1b7f3a", s=25, zorder=1),
}


def save_overlay_with_errors(img, df, A, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    H, W, _ = img.shape
    fig, ax = plt.subplots(figsize=(W / 70, H / 70), dpi=110)
    ax.imshow(img, alpha=0.5)
    for cls, g in df.groupby("cls"):
        st = STYLE.get(cls, dict(marker="+", color="k", s=30))
        ec = "navy" if cls in ("JADES_Te", "JADES_upper_limit") else st["color"]
        if cls == "JADES_unpaired_triangle":
            ec = "red"
        if cls == "JADES_binned":
            for _, r in g.iterrows():
                ax.plot([A.px(r.x_lo), A.px(r.x_hi)], [r.py, r.py], color="navy", lw=1.5)
            ax.plot([], [], color="navy", label=f"{cls} ({len(g)})")
            continue
        if st["marker"] in ("x", "+", "_"):
            ax.scatter(g.px, g.py, c=ec, marker=st["marker"], s=st["s"] * 2.5,
                       linewidths=1.6, label=f"{cls} ({len(g)})")
        else:
            ax.scatter(g.px, g.py, facecolors="none", edgecolors=ec, marker=st["marker"],
                       s=st["s"] * 2.5, linewidths=1.4, label=f"{cls} ({len(g)})")
        for _, r in g[g["flags"].fillna("").str.len() > 0].iterrows():
            ax.text(r.px + 6, r.py - 6, "?", color="magenta", fontsize=7, weight="bold")
        for _, r in g.iterrows():
            if np.isfinite(r.yerr_lo) or np.isfinite(r.yerr_hi):
                y0 = A.py(r.y - (r.yerr_lo if np.isfinite(r.yerr_lo) else 0))
                y1 = A.py(r.y + (r.yerr_hi if np.isfinite(r.yerr_hi) else 0))
                ax.plot([r.px, r.px], [y0, y1], color="red", lw=1)
            if np.isfinite(r.xerr_lo) or np.isfinite(r.xerr_hi):
                x0 = A.px(r.x - (r.xerr_lo if np.isfinite(r.xerr_lo) else 0))
                x1 = A.px(r.x + (r.xerr_hi if np.isfinite(r.xerr_hi) else 0))
                ax.plot([x0, x1], [r.py, r.py], color="red", lw=1)
            if cls == "JADES_upper_limit" and np.isfinite(r.arrow_tip_y):
                ax.annotate("", xy=(r.px, A.py(r.arrow_tip_y)), xytext=(r.px, r.py),
                            arrowprops=dict(arrowstyle="->", color="navy", lw=0.8))
    ax.legend(loc="lower left", fontsize=8, framealpha=0.9)
    ax.set_axis_off()
    fig.savefig(path, bbox_inches="tight")
    plt.close(fig)


def save_reconstruction(df, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(9, 6.5))
    for cls, g in df.groupby("cls"):
        st = STYLE.get(cls, dict(marker="+", color="k", s=30))
        if cls == "JADES_binned":
            for _, r in g.iterrows():
                ax.plot([r.x_lo, r.x_hi], [r.y, r.y], color=st["color"], lw=6, solid_capstyle="butt")
            ax.plot([], [], color=st["color"], lw=6, label=f"{cls} ({len(g)})")
            continue
        yerr = None
        if g[["yerr_lo", "yerr_hi"]].notna().any().any():
            yerr = np.vstack([g.yerr_lo.fillna(0), g.yerr_hi.fillna(0)])
        xerr = None
        if g[["xerr_lo", "xerr_hi"]].notna().any().any():
            xerr = np.vstack([g.xerr_lo.fillna(0), g.xerr_hi.fillna(0)])
        if cls == "JADES_upper_limit":
            ax.errorbar(g.x, g.y, xerr=xerr, yerr=0.1, uplims=True, fmt="v", color=st["color"],
                        ecolor="lightblue", ms=6, label=f"{cls} ({len(g)})", zorder=st["zorder"])
            continue
        if yerr is not None or xerr is not None:
            ax.errorbar(g.x, g.y, xerr=xerr, yerr=yerr, fmt="none", ecolor="lightblue",
                        zorder=st["zorder"] - 0.5, lw=1)
        ax.scatter(g.x, g.y, marker=st["marker"], c=st["color"], s=st["s"], zorder=st["zorder"],
                   label=f"{cls} ({len(g)})")
    ax.set_xlim(7.07, 9.03)
    ax.set_ylim(-1.95, 0.30)
    ax.set_xlabel("12 + log(O/H)")
    ax.set_ylabel("log(N/O)")
    ax.legend(fontsize=7, loc="upper left", ncol=2)
    ax.set_title("Reconstructed from digitised catalogue")
    fig.tight_layout()
    fig.savefig(path, dpi=130)
    plt.close(fig)


# =============================================================================

def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("figure", help="PDF / PNG / JPG of the figure")
    ap.add_argument("--outdir", default="digitized")
    ap.add_argument("--debug", action="store_true")
    args = ap.parse_args()

    os.makedirs(args.outdir, exist_ok=True)
    img = load_image(args.figure)
    print(f"[load] image {img.shape[1]} x {img.shape[0]} px")

    frame = find_frame(img)
    print(f"[frame] top={frame[0]} bottom={frame[1]} left={frame[2]} right={frame[3]}")
    A = Axes(calibrate(img, frame, args.debug), frame)

    df = extract(img, A, args.debug)

    df.to_csv(os.path.join(args.outdir, "points_all.csv"), index=False, float_format="%.4f")
    for cls, g in df.groupby("cls"):
        g.dropna(axis=1, how="all").to_csv(os.path.join(args.outdir, f"points_{cls}.csv"),
                                           index=False, float_format="%.4f")
    save_overlay_with_errors(img, df, A, os.path.join(args.outdir, "overlay.png"))
    save_reconstruction(df, os.path.join(args.outdir, "reconstruction.png"))

    print("\nDetected points per class:")
    print(df.cls.value_counts().to_string())
    nflag = (df["flags"].fillna("") != "").sum()
    print(f"\n{nflag} detections carry a flag (split / ambiguous) - check them in overlay.png")


if __name__ == "__main__":
    main()
