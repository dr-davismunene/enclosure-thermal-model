"""Finite-volume solver for k div grad T + q = 0 with convective (Robin) boundaries."""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve


@dataclass
class Enclosure:
    width: float                      # m (x)
    height: float                     # m (y)
    conductivity: float               # W/(m K)
    h: dict                           # heat-transfer coefficient per side: left, right, bottom, top (W/m^2 K)
    t_ambient: dict                   # ambient temperature per side (deg C)
    source_power: float = 0.0         # W per metre depth
    source_box: tuple | None = None   # (x0, x1, y0, y1) in m; whole domain if None


def solve_steady(enc: Enclosure, nx=60, ny=40):
    """Return dict with x, y, temperature field T[ny, nx], max temperature and boundary heat losses (W/m)."""
    dx, dy = enc.width / nx, enc.height / ny
    x = (np.arange(nx) + 0.5) * dx
    y = (np.arange(ny) + 0.5) * dy
    xx, yy = np.meshgrid(x, y)
    if enc.source_box is None:
        inside = np.ones((ny, nx), bool)
    else:
        x0, x1, y0, y1 = enc.source_box
        inside = (xx >= x0) & (xx <= x1) & (yy >= y0) & (yy <= y1)
    if enc.source_power and not inside.any():
        raise ValueError("source box contains no cells; refine the grid")
    q = np.where(inside, enc.source_power / (inside.sum() * dx * dy), 0.0) if enc.source_power else np.zeros((ny, nx))
    k = enc.conductivity
    idx = np.arange(nx * ny).reshape(ny, nx)
    rows, cols, vals = [], [], []
    rhs = (q * dx * dy).ravel().copy()
    gx, gy = k * dy / dx, k * dx / dy

    def add(r, c, v):
        rows.append(r)
        cols.append(c)
        vals.append(v)

    def boundary_conductance(side, length, dist):
        h = enc.h[side]
        return 0.0 if h == 0 else length / (dist / k + 1.0 / h)

    g_side = {"left": boundary_conductance("left", dy, dx / 2), "right": boundary_conductance("right", dy, dx / 2),
              "bottom": boundary_conductance("bottom", dx, dy / 2), "top": boundary_conductance("top", dx, dy / 2)}
    for j in range(ny):
        for i in range(nx):
            p = idx[j, i]
            diag = 0.0
            for di, dj, g, side in ((-1, 0, gx, "left"), (1, 0, gx, "right"), (0, -1, gy, "bottom"), (0, 1, gy, "top")):
                ii, jj = i + di, j + dj
                if 0 <= ii < nx and 0 <= jj < ny:
                    add(p, idx[jj, ii], -g)
                    diag += g
                else:
                    gb = g_side[side]
                    diag += gb
                    rhs[p] += gb * enc.t_ambient[side]
            add(p, p, diag)
    a = coo_matrix((vals, (rows, cols)), shape=(nx * ny, nx * ny)).tocsr()
    t = spsolve(a, rhs).reshape(ny, nx)
    losses = {"left": float(np.sum(g_side["left"] * (t[:, 0] - enc.t_ambient["left"]))),
              "right": float(np.sum(g_side["right"] * (t[:, -1] - enc.t_ambient["right"]))),
              "bottom": float(np.sum(g_side["bottom"] * (t[0, :] - enc.t_ambient["bottom"]))),
              "top": float(np.sum(g_side["top"] * (t[-1, :] - enc.t_ambient["top"])))}
    return {"x": x, "y": y, "T": t, "T_max": float(t.max()), "losses": losses,
            "generated": float(q.sum() * dx * dy)}


def compare_to_sensors(result, sensors):
    """Bias and RMSE of the model against point measurements [(x, y, T_measured), ...]."""
    from scipy.interpolate import RegularGridInterpolator

    interp = RegularGridInterpolator((result["y"], result["x"]), result["T"], bounds_error=False, fill_value=None)
    pts = np.array([[s[1], s[0]] for s in sensors])
    err = interp(pts) - np.array([s[2] for s in sensors])
    return {"bias": float(err.mean()), "rmse": float(np.sqrt(np.mean(err**2))), "errors": err}
