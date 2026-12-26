"""Digitise Fig. 1 of Röhrig et al. (1975), Nucl. Eng. Des. 34, 157-167 (doi:10.1016/0029-5493(75)90164-8):
'Hydrogen permeation under dry Ar/H2 mixtures', Incoloy 800 tube (o.d. 33.3 mm, wall 3.3 mm), permeation rate J
[cm3/(m2 h)] against H2 partial pressure [mbar] at 950, 900, 850, 800, 750, 700 and 600 C.

How the points are read, so that every number can be checked:
  1. The page (journal p. 161) is the 300 dpi 1-bit scan embedded in the PDF; Fig. 1 is cropped from it.
  2. Axes: every tick mark along the bottom and left frame is located; each is matched to the nearest
     multiple 1-9 of a decade; a straight line pixel = a + b log10(value) is fitted, dropping ticks more
     than 3.5 px off (hand-drawn ticks). The fit residuals are written to the output.
  3. Markers: one seed per marker was placed by eye (SEEDS below; a marker the eye finds but whose
     template score is low is listed in REJECTED with the reason). Each seed is moved to the best match,
     within 12 px, of that isotherm's own legend symbol (normalised cross-correlation), so the eye only
     says which marker it is and the template says where it is. Every point's match score and move are
     written out; an overlay PNG shows every point on the figure for checking.
Writes <outdir>/rohrig1975_fig1_digitised.csv and .json (with the calibration and provenance) and
<outdir>/rohrig1975_fig1_digitised_overlay.png.

Usage: python digitise_rohrig1975.py <Röhrig 1975 PDF> <outdir>
"""
import csv
import json
import os
import subprocess
import sys
import tempfile

import numpy as np
from PIL import Image, ImageDraw
from scipy.signal import fftconvolve

pdf, outdir = sys.argv[1], sys.argv[2]
PAGE = 5                                       # PDF page holding Fig. 1 (journal p. 161)
CROP = (280, 280, 1700, 1420)                  # x0, y0, x1, y1 of Fig. 1 on the 2250 x 3150 px page
TEMPS = [950, 900, 850, 800, 750, 700, 600]
#: legend symbol of each isotherm: x0, x1, y0, y1 in the cropped figure
LEGEND = {950: (299, 308, 264, 274), 900: (298, 312, 300, 315), 850: (297, 312, 339, 353), 800: (298, 310, 384, 397),
          750: (297, 311, 425, 441), 700: (299, 308, 470, 479), 600: (300, 310, 511, 521)}
#: one seed per marker, placed by eye on the cropped figure (x, y in px)
SEEDS = {
    950: [(300, 673), (347, 652), (450, 578), (493, 545), (638, 459), (722, 397), (823, 338), (921, 273), (958, 256),
          (1015, 228), (1088, 182), (1190, 127)],
    900: [(307, 700), (447, 631), (525, 587), (640, 516), (726, 452), (826, 389), (958, 303), (1015, 270), (1089, 232),
          (1189, 176), (1290, 124)],
    850: [(303, 731), (350, 704), (447, 646), (490, 640), (637, 550), (722, 492), (824, 423), (922, 353), (958, 331),
          (1016, 305), (1088, 266), (1153, 243), (1188, 224)],
    800: [(303, 758), (447, 696), (522, 660), (639, 607), (723, 551), (825, 485), (880, 434), (957, 386), (1015, 360),
          (1087, 323), (1154, 291), (1187, 279), (1256, 247)],
    750: [(447, 733), (522, 701), (637, 650), (723, 610), (824, 544), (880, 502), (955, 455), (1011, 423), (1086, 378),
          (1152, 349), (1188, 336), (1251, 308), (1286, 297)],
    700: [(447, 800), (520, 759), (638, 689), (720, 657), (820, 614), (880, 577), (950, 531), (1006, 493), (1080, 450),
          (1147, 412), (1207, 389), (1245, 371), (1283, 362)],
    600: [(824, 746), (880, 718), (952, 690), (1010, 657), (1082, 622), (1146, 580), (1178, 561), (1243, 512), (1276, 493)],
}
REJECTED = [(950, (1156, 142), "where the dash-dot sqrt(p) guide crosses the 950 C curve; template score 0.44, "
                               "below every accepted 950 C marker (0.65-0.92)")]
R = 12                                          # search radius around a seed, px

# ---------------------------------------------------------------- the page image
with tempfile.TemporaryDirectory() as tmp:
    subprocess.run(["pdfimages", "-png", "-f", str(PAGE), "-l", str(PAGE), pdf, os.path.join(tmp, "p")], check=True)
    page = np.array(Image.open(os.path.join(tmp, "p-000.png")).convert("L"))
assert page.shape == (3150, 2250), page.shape
fig = page[CROP[1]:CROP[3], CROP[0]:CROP[2]]
dark = (fig < 128).astype(float)


# ---------------------------------------------------------------- axes
def runs(counts, thr):
    out, start = [], None
    for j, v in enumerate(counts):
        if v >= thr and start is None:
            start = j
        if v < thr and start is not None:
            out.append((start + j - 1) / 2); start = None
    return out


def calibrate(ticks, guess, lo, hi):
    exp = [np.log10(m * 10.0 ** k) for k in range(lo, hi + 1) for m in range(1, 10)]
    pairs = []
    for p in ticks:
        v = (p - guess[0]) / guess[1]
        j = int(np.argmin([abs(e - v) for e in exp]))
        if abs(exp[j] - v) < 0.04:
            pairs.append((p, exp[j]))
    P = np.array(pairs)
    keep = np.ones(len(P), bool)
    for _ in range(5):
        b, a = np.polyfit(P[keep, 1], P[keep, 0], 1)
        res = P[:, 0] - (a + b * P[:, 1])
        new = np.abs(res) <= 3.5
        if (new == keep).all():
            break
        keep = new
    return dict(a=float(a), b=float(b), ticks_used=int(keep.sum()), ticks_found=len(P),
                rms_px=float(np.sqrt((res[keep] ** 2).mean())), max_dropped_px=float(np.abs(res[~keep]).max()) if (~keep).any() else 0.0)


xticks = [x + 62 for x in runs(dark[1058:1070, 62:1380].sum(0), 8)]     # above the bottom frame
yticks = [y + 40 for y in runs(dark[40:1068, 60:70].sum(1), 7)]         # right of the left frame
CAL = dict(x=calibrate(xticks, (388.5, 332.0), -1, 3), y=calibrate(yticks, (1305.5, -346.5), 0, 3))


# ---------------------------------------------------------------- markers
def ncc_map(img, t):
    t = t - t.mean(); t /= np.sqrt((t ** 2).sum()); n = t.size; one = np.ones_like(t)
    s = fftconvolve(img, one[::-1, ::-1], mode="same"); s2 = fftconvolve(img ** 2, one[::-1, ::-1], mode="same")
    return fftconvolve(img, t[::-1, ::-1], mode="same") / np.sqrt(np.maximum(s2 - s ** 2 / n, 1e-9))


rows = []
for T in TEMPS:
    x0, x1, y0, y1 = LEGEND[T]
    m = ncc_map(dark, dark[y0 - 1:y1 + 2, x0 - 1:x1 + 2].copy())
    for sx, sy in SEEDS[T]:
        w = m[sy - R:sy + R + 1, sx - R:sx + R + 1]
        iy, ix = np.unravel_index(np.argmax(w), w.shape)
        x, y = sx - R + ix, sy - R + iy
        lp = (x - CAL["x"]["a"]) / CAL["x"]["b"]
        lj = (y - CAL["y"]["a"]) / CAL["y"]["b"]
        P_mbar, J_cm3 = 10 ** lp, 10 ** lj
        rows.append(dict(T_C=T, P_mbar=P_mbar, J_cm3_m2_h=J_cm3, P_Pa=P_mbar * 100.0,
                         J_mol_m2_s=J_cm3 / 22414.0 / 3600.0, x_px=int(x), y_px=int(y),
                         score=round(float(w.max()), 3), moved_px=round(float(np.hypot(ix - R, iy - R)), 1)))
rows.sort(key=lambda r: (-r["T_C"], r["P_mbar"]))
assert all(r["moved_px"] <= R for r in rows)

# ---------------------------------------------------------------- outputs
os.makedirs(outdir, exist_ok=True)
stem = os.path.join(outdir, "rohrig1975_fig1_digitised")
with open(stem + ".csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0]))
    w.writeheader()
    for r in rows:
        w.writerow({k: (f"{v:.5g}" if isinstance(v, float) else v) for k, v in r.items()})
json.dump(dict(
    source="H.D. Röhrig, R. Hecker, J. Blumensaat, J. Schaefer, Nucl. Eng. Des. 34 (1975) 157-167, "
           "doi:10.1016/0029-5493(75)90164-8, Fig. 1 'Hydrogen permeation under dry Ar/H2 mixtures'",
    specimen="Incoloy 800 tube, o.d. 33.3 mm, wall 3.3 mm, length about 120 mm; H2 in Ar inside (dried over P2O5), "
             "Ar sweep outside to a gas chromatograph; up to 5 bar and 950 C (Section 3.1)",
    units="P_mbar: H2 partial pressure; J_cm3_m2_h: permeation rate as plotted, cm3/(m2 h), taken as cm3(STP); "
          "J_mol_m2_s = J_cm3_m2_h / 22414 / 3600; P_Pa = 100 P_mbar",
    digitised="by digitise_rohrig1975.py from the 300 dpi scan in the PDF: axes from the tick marks, markers by template "
              "matching to the legend symbols from seeds placed by eye",
    calibration=CAL, rejected=[dict(T_C=t, seed=s, reason=why) for t, s, why in REJECTED],
    reading_uncertainty="calibration rms about 2 px (0.006 decades); hand-drawn ticks deviate by up to 7 px (0.02 decades, "
                        "5 %); take 0.02 decades in P and J",
    points=rows), open(stem + ".json", "w"), indent=1, ensure_ascii=False)
img = Image.fromarray(fig).convert("RGB"); dr = ImageDraw.Draw(img)
for r in rows:
    dr.ellipse([r["x_px"] - 3, r["y_px"] - 3, r["x_px"] + 3, r["y_px"] + 3], fill=(230, 0, 0))
img.save(stem + "_overlay.png")
print(f"{len(rows)} points; x axis: {CAL['x']['ticks_used']}/{CAL['x']['ticks_found']} ticks, rms {CAL['x']['rms_px']:.2f} px; "
      f"y axis: {CAL['y']['ticks_used']}/{CAL['y']['ticks_found']} ticks, rms {CAL['y']['rms_px']:.2f} px; "
      f"scores {min(r['score'] for r in rows):.2f}-{max(r['score'] for r in rows):.2f}, moves <= {max(r['moved_px'] for r in rows)} px")
for T in TEMPS:
    print(T, sum(r["T_C"] == T for r in rows), "points")
