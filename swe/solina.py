from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy import ndimage

DATA = Path(__file__).resolve().parents[1] / "data" / "solina_terrain.npz"

LAKE_LEVEL = 413.0
CREST = LAKE_LEVEL + 7.0
MAX_DEPTH = 60.0
DAM_P1 = np.array([70.0, 70.0])
DAM_P2 = np.array([84.0, 61.0])
LAKE_SEED = (75, 50)


@dataclass
class Breach:
    width: float = 150.0
    position: float = 0.5
    depth: float = 40.0


def evenly_spaced(n: int, total_width: float, depth: float = 40.0, first: float = 0.25, last: float = 0.75):
    positions = [0.5 * (first + last)] if n == 1 else np.linspace(first, last, n)
    return [Breach(width=total_width / n, position=float(p), depth=depth) for p in positions]


def load_terrain(coarsen: int = 1, refine: int = 1):
    d = np.load(DATA)
    z = d["z"].astype(float)
    dx = float(d["dx"])
    if refine > 1:
        z = ndimage.zoom(z, refine, order=1, mode="nearest", grid_mode=True)
        dx /= refine
    if coarsen > 1:
        nx, ny = (s // coarsen * coarsen for s in z.shape)
        z = z[:nx, :ny].reshape(nx // coarsen, coarsen, ny // coarsen, coarsen).mean(axis=(1, 3))
        dx *= coarsen
    return z, dx


def _dam_distance(shape, dx, scale):
    p1, p2 = DAM_P1 * scale, DAM_P2 * scale
    ix, iy = np.indices(shape) + 0.5
    d = p2 - p1
    s = ((ix - p1[0]) * d[0] + (iy - p1[1]) * d[1]) / (d @ d)
    sc = np.clip(s, 0, 1)
    dist = np.hypot(ix - (p1[0] + sc * d[0]), iy - (p1[1] + sc * d[1])) * dx
    side = (ix - p1[0]) * d[1] - (iy - p1[1]) * d[0]
    return dist, s, side


def build(breach: "Breach | list[Breach] | None" = None, coarsen: int = 1, refine: int = 1, dam_thickness: float = 60.0,
          breach_reach: float = 150.0):
    z, dx = load_terrain(coarsen, refine)
    scale = 50.0 / dx
    dist, s, side = _dam_distance(z.shape, dx, scale)

    dam = (dist <= dam_thickness / 2 + dx / 2) & (s >= 0) & (s <= 1) & (z < CREST)
    bed = z.copy()
    bed[dam] = CREST

    seed = (int(LAKE_SEED[0] * scale), int(LAKE_SEED[1] * scale))
    labels, _ = ndimage.label((bed <= LAKE_LEVEL + 0.5) & ~dam)
    assert labels[seed] > 0, "punkt startowy poza zbiornikiem"
    lake = labels == labels[seed]
    assert not lake[int(80 * scale), int(74 * scale)], "zbiornik przecieka przez zaporę"

    d_shore = ndimage.distance_transform_edt(lake | dam) * dx
    d_dam = np.where(lake, dist, 0)
    depth = MAX_DEPTH * np.clip(d_shore / 250.0, 0, 1) * (0.5 + 0.5 * np.exp(-d_dam / 1500.0))
    bed[lake] = LAKE_LEVEL - np.maximum(depth[lake], 1.0)

    breaches = [] if breach is None else [breach] if isinstance(breach, Breach) else list(breach)
    length = np.linalg.norm(DAM_P2 - DAM_P1) * 50.0
    notch = np.zeros_like(dam)
    for b in breaches:
        along = (s - b.position) * length
        cut = (np.abs(along) <= b.width / 2) & (dist <= breach_reach) & ~lake
        bed[cut] = np.minimum(bed[cut], LAKE_LEVEL - b.depth)
        notch |= cut

    h0 = np.where(lake, LAKE_LEVEL - bed, 0.0)
    info = {"lake": lake, "dam": dam, "notch": notch, "dam_length": np.linalg.norm(DAM_P2 - DAM_P1) * 50.0,
            "downstream": (side < 0) & ~dam}
    return bed, h0, dx, info
