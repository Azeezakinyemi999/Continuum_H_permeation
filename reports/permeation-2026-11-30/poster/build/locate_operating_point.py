"""Poster 5: where the operating point (873 K, 1 bar) falls on the Type 2 regime map of the defective oxide.

The map's grid was not saved, but its axes follow from the grid definition in fig_regime_map.py and the report
caption: x = 1000/T for 141 temperatures evenly spaced over 573-1273 K, y = log P for 141 pressures evenly spaced
in log over 1e-7 to 1e7 Pa, each axis running from the outer edge of its first cell to the outer edge of its last
(half a cell beyond the first and last points). The plot frame is found on the map's 600 dpi PNG as the
rectangle of long straight black lines; the point is placed inside it.

    python poster/build/locate_operating_point.py
Reads poster/build/assets/C4_T2.png (the map as the posters use it) and assets.json; writes
poster/build/assets/operating_point.json {"C4_T2": {"x_mm", "y_mm"}}: mm from the figure's top-left at paper size.
"""
import json
import pathlib

import numpy as np
from PIL import Image

HERE = pathlib.Path(__file__).resolve().parent
ASSETS = HERE / "assets"
FIG = "C4_T2"
T_OP, P_OP = 873.0, 1e5

man = json.loads((ASSETS / "assets.json").read_text())[FIG]
im = np.asarray(Image.open(ASSETS / man["png"]).convert("RGB")).astype(int)
dark = (im.max(axis=2) < 60)
h, w = dark.shape


def longest_runs(mask):
    """Longest run of True in each row of mask."""
    out = np.zeros(mask.shape[0], int)
    for i, row in enumerate(mask):
        d = np.diff(np.concatenate([[0], row.astype(int), [0]]))
        starts, ends = np.flatnonzero(d == 1), np.flatnonzero(d == -1)
        out[i] = (ends - starts).max() if len(starts) else 0
    return out


def spine_centres(runs, limit):
    """Centres of the first and last bands of lines longer than limit (the two parallel spines)."""
    idx = np.flatnonzero(runs > limit)
    assert len(idx) >= 2, "no frame found"
    groups = np.split(idx, np.flatnonzero(np.diff(idx) > 1) + 1)
    return groups[0].mean(), groups[-1].mean()


top, bottom = spine_centres(longest_runs(dark), 0.5 * w)
left, right = spine_centres(longest_runs(dark.T), 0.4 * h)

T = np.linspace(573.0, 1273.0, 141)
x = 1000.0 / T
xe = np.concatenate([[x[0] + (x[0] - x[1]) / 2], (x[:-1] + x[1:]) / 2, [x[-1] - (x[-2] - x[-1]) / 2]])
ly = np.linspace(-7.0, 7.0, 141)
ye = np.concatenate([[ly[0] - (ly[1] - ly[0]) / 2], (ly[:-1] + ly[1:]) / 2, [ly[-1] + (ly[-1] - ly[-2]) / 2]])
fx = (1000.0 / T_OP - xe.min()) / (xe.max() - xe.min())          # 0 at the left (hot) edge
fy = (np.log10(P_OP) - ye.min()) / (ye.max() - ye.min())          # 0 at the bottom
px, py = left + fx * (right - left), bottom - fy * (bottom - top)
mm_per_px = man["w_mm"] / w
out = {FIG: dict(x_mm=round(px * mm_per_px, 2), y_mm=round(py * mm_per_px, 2),
                 frame_mm=[round(v * mm_per_px, 2) for v in (left, top, right, bottom)],
                 point=dict(T_K=T_OP, P_Pa=P_OP))}
(ASSETS / "operating_point.json").write_text(json.dumps(out, indent=1))
print(json.dumps(out))
