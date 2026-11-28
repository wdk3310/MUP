import numpy as np
from PyMPDATA import ScalarField, Solver, Stepper, VectorField, Options, boundary_conditions

X, Y = 0, 1


class ShallowWaterSolver:
    def __init__(self, *, h_initial: np.ndarray, bed: np.ndarray, options: Options = None,
                 eps: float = 1e-3, wet_dry_fix: bool = True, manning: float = 0.0, u_max: float = None):
        options = options or Options(nonoscillatory=True, infinite_gauge=True)
        grid = h_initial.shape
        self.bed = np.asarray(bed, dtype=float)
        self.eps = eps
        self.wet_dry_fix = wet_dry_fix
        self.manning = manning
        self.u_max = u_max
        stepper = Stepper(options=options, n_dims=len(grid))
        kwargs = {
            "boundary_conditions": [boundary_conditions.Periodic()] * len(grid),
            "halo": options.n_halo,
        }
        advectees = {
            "h": ScalarField(np.asarray(h_initial, dtype=float), **kwargs),
            "uh": ScalarField(np.zeros(grid), **kwargs),
            "vh": ScalarField(np.zeros(grid), **kwargs),
        }
        self.advector = VectorField(
            (np.zeros((grid[X] + 1, grid[Y])), np.zeros((grid[X], grid[Y] + 1))), **kwargs
        )
        self.solvers = {k: Solver(stepper, v, self.advector) for k, v in advectees.items()}
        self.max_courant = 0.0

    def __getitem__(self, key):
        return self.solvers[key].advectee.get()

    @property
    def zeta(self):
        return self["h"] + self.bed

    def grad_zeta(self, axis):
        h = self["h"]
        zeta = h + self.bed
        n = h.shape[axis]
        face = np.zeros(tuple(s + 1 if a == axis else s for a, s in enumerate(h.shape)))
        if n > 1:
            dz = np.diff(zeta, axis=axis)
            if self.wet_dry_fix:
                wet = h > self.eps
                lo = [slice(None)] * h.ndim
                hi = [slice(None)] * h.ndim
                lo[axis], hi[axis] = slice(None, -1), slice(1, None)
                lo, hi = tuple(lo), tuple(hi)
                blocked = (~wet[hi] & (self.bed[hi] > zeta[lo])) | (~wet[lo] & (self.bed[lo] > zeta[hi]))
                blocked |= ~wet[hi] & ~wet[lo]
                dz = np.where(blocked, 0.0, dz)
            inner = [slice(None)] * h.ndim
            inner[axis] = slice(1, -1)
            face[tuple(inner)] = dz
        lo = [slice(None)] * h.ndim
        hi = [slice(None)] * h.ndim
        lo[axis], hi[axis] = slice(None, -1), slice(1, None)
        return 0.5 * (face[tuple(lo)] + face[tuple(hi)])

    def _apply_half_rhs(self, *, key, axis, g_times_dt_over_dxy):
        self[key][:] -= 0.5 * g_times_dt_over_dxy * self["h"] * self.grad_zeta(axis)

    def _update_courant_numbers(self, *, axis, key, mask, dt_over_dxy):
        velocity = np.zeros_like(mask, dtype=float)
        np.divide(self[key], self["h"], where=mask, out=velocity)
        n = velocity.shape[axis]
        comp = self.advector.get_component(axis)
        if n < 2:
            return
        lo = [slice(None)] * velocity.ndim
        lo[axis] = slice(None, -1)
        velocity_at_faces = velocity[tuple(lo)] + np.diff(velocity, axis=axis) / 2
        inner = [slice(None)] * velocity.ndim
        inner[axis] = slice(1, -1)
        courant = comp[tuple(inner)]
        courant[:] = velocity_at_faces * dt_over_dxy[axis]
        c = np.amax(np.abs(courant))
        self.max_courant = max(self.max_courant, c)
        if c > 1:
            raise ValueError(f"liczba Couranta {c:.2f} > 1 - zmniejsz krok czasowy")

    def step(self, *, g, dt_over_dxy, dt=None):
        mask = self["h"] > self.eps
        for key in ("uh", "vh"):
            self[key][~mask] = 0.0
        for axis, key in enumerate(("uh", "vh")):
            self._update_courant_numbers(axis=axis, key=key, mask=mask, dt_over_dxy=dt_over_dxy)
        self.solvers["h"].advance(n_steps=1)
        for axis, key in enumerate(("uh", "vh")):
            self._apply_half_rhs(key=key, axis=axis, g_times_dt_over_dxy=g * dt_over_dxy[axis])
            self.solvers[key].advance(n_steps=1)
            self._apply_half_rhs(key=key, axis=axis, g_times_dt_over_dxy=g * dt_over_dxy[axis])
        if self.manning > 0:
            assert dt is not None, "tarcie wymaga podania dt"
            self._apply_friction(g=g, dt=dt)

    def _apply_friction(self, *, g, dt):
        h = self["h"]
        wet = h > self.eps
        hw = np.where(wet, h, 1.0)
        speed = np.hypot(self["uh"], self["vh"]) / hw
        factor = 1.0 + dt * g * self.manning**2 * speed / hw ** (4 / 3)
        if self.u_max is not None:
            factor = np.maximum(factor, speed / self.u_max)
        for key in ("uh", "vh"):
            self[key][:] = np.where(wet, self[key] / factor, 0.0)

    def __call__(self, *, nt: int, g: float, dt_over_dxy: tuple, outfreq: int, callback=None, dt=None):
        output = {k: [] for k in self.solvers}
        for it in range(nt + 1):
            if it != 0:
                self.step(g=g, dt_over_dxy=dt_over_dxy, dt=dt)
                if callback is not None:
                    callback(self)
            if it % outfreq == 0:
                for key in self.solvers:
                    output[key].append(self[key].copy())
        return {k: np.array(v) for k, v in output.items()}
