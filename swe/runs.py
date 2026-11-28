import time

import numpy as np

from .solina import Breach, build
from .solver import ShallowWaterSolver

G = 9.81
MANNING = 0.035
U_MAX = 40.0


def run_breach(breach: Breach, *, coarsen: int = 1, refine: int = 1, t_end: float = 900.0, courant_dt: float = 0.4,
               out_every: float = 10.0, snapshots=(60, 300, 900)):
    bed, h0, dx, info = build(breach, coarsen=coarsen, refine=refine)
    dt = courant_dt * dx / 50.0
    nt = int(round(t_end / dt))
    every = max(1, int(round(out_every / dt)))
    snap_steps = {int(round(s / dt)): s for s in snapshots}

    solver = ShallowWaterSolver(h_initial=h0, bed=bed, manning=MANNING, u_max=U_MAX)
    down = info["downstream"]
    t, v_down, v_lake, snaps = [0.0], [0.0], [h0[info["lake"]].sum() * dx**2], {}
    h_max = h0.copy()
    wall = time.time()
    for it in range(1, nt + 1):
        solver.step(g=G, dt_over_dxy=(dt / dx, dt / dx), dt=dt)
        h = solver["h"]
        np.maximum(h_max, h, out=h_max)
        if it % every == 0:
            t.append(it * dt)
            v_down.append(h[down].sum() * dx**2)
            v_lake.append(h[info["lake"]].sum() * dx**2)
        if it in snap_steps:
            snaps[snap_steps[it]] = h.copy()
    t, v_down = np.array(t), np.array(v_down)
    return {
        "t": t, "V_down": v_down, "V_lake": np.array(v_lake),
        "Q": np.gradient(v_down, t),
        "h_max": h_max, "snaps": snaps, "bed": bed, "h0": h0, "dx": dx, "info": info,
        "dt": dt, "nt": nt, "max_courant": solver.max_courant, "wall": time.time() - wall,
    }
