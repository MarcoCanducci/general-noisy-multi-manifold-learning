"""Renderer-independent 3-D scene description and its two browser backends.

``plotly`` draws the scene with WebGL in the browser (interactive, nothing rendered on the
server, works everywhere). ``pyvista`` renders the scene with VTK on the server and shows the
image, with sliders for the camera; it needs an off-screen OpenGL library (a display, EGL or
OSMesa) and is meant for very large scenes or publication-quality views.
"""
from __future__ import annotations

import subprocess
import sys
from dataclasses import dataclass, field
from functools import lru_cache

import numpy as np

__all__ = ["Scene", "pyvista_available", "render", "to_xyz"]


def to_xyz(P) -> np.ndarray:
    """Pad 2-column coordinates with z = 0."""
    P = np.asarray(P, float)
    if P.shape[1] == 2:
        P = np.c_[P, np.zeros(len(P))]
    return np.ascontiguousarray(P[:, :3])


@dataclass
class Scene:
    """Ordered list of layers: ("points", name, xyz, colors, size, opacity) and
    ("lines", name, nodes, edges, color, width). ``colors`` is a hex string or an (n, 3) uint8
    array; line ``color`` is a hex string."""

    layers: list = field(default_factory=list)
    labels: tuple = ("x", "y", "z")
    flat: bool = False
    bounds: tuple | None = None       # (lo, hi): the axes keep this extent whatever layers are shown
    camera: dict | None = None        # plotly camera to draw with (the one the user left), or None for the default
    perspective: bool = True          # False: parallel projection, sizes do not depend on the distance
    zoom: float = 1.0                 # magnification of the box of the axes (how a parallel view is zoomed)

    def proportions(self):
        """Sides of the box of the axes, scaled so that their geometric mean is 1 (as plotly does for data),
        or None when the axes follow the layers."""
        if self.bounds is None or self.flat:
            return None
        lo, hi = self.extent()
        span = 1.04 * np.maximum(hi - lo, 1e-12)
        live = span > 1e-9 * span.max()
        ar = np.where(live, span / np.exp(np.log(span[live]).mean()), 1e-3)
        return ar

    def extent(self):
        """(lo, hi) of the axes: ``bounds`` widened to hold every layer, or the extent of the layers."""
        lo = hi = None
        if self.bounds is not None:
            lo, hi = (np.asarray(b, float).copy() for b in self.bounds)
        for layer in self.layers:
            P = layer[2]
            lo = P.min(0) if lo is None else np.minimum(lo, P.min(0))
            hi = P.max(0) if hi is None else np.maximum(hi, P.max(0))
        return lo, hi

    def points(self, name, xyz, color="#2a78d6", size=2.0, opacity=1.0):
        xyz = to_xyz(xyz)
        if len(xyz):
            self.layers.append(("points", name, xyz, color, float(size), float(opacity)))
        return self

    def lines(self, name, nodes, edges, color="#0b0b0b", width=2.0):
        nodes, edges = to_xyz(nodes), np.asarray(edges, int).reshape(-1, 2)
        if len(edges):
            self.layers.append(("lines", name, nodes, edges, color, float(width)))
        return self

    def sphere(self, name, centre, radius, color="#0b0b0b"):
        """A ball of the given radius as a wire globe: meridians and parallels (one circle in a flat scene)."""
        t = np.linspace(0, 2 * np.pi, 49)
        c = np.asarray(to_xyz(np.atleast_2d(centre))[0])
        z = np.zeros_like(t)
        if self.flat:
            rings = [np.c_[np.cos(t), np.sin(t), z]]
        else:
            rings = [np.c_[np.cos(a) * np.sin(t), np.sin(a) * np.sin(t), np.cos(t)] for a in np.arange(6) * np.pi / 6]
            rings += [np.c_[np.cos(b) * np.cos(t), np.cos(b) * np.sin(t), np.sin(b) + z] for b in np.radians([-60, -30, 0, 30, 60])]
        nodes = np.vstack([c + radius * r for r in rings])
        edges = np.vstack([np.c_[np.arange(48), np.arange(1, 49)] + 49 * k for k in range(len(rings))])
        return self.lines(name, nodes, edges, color, 2.0)


@lru_cache(maxsize=1)
def pyvista_available() -> bool:
    """True if PyVista can render off-screen here (probed in a subprocess, because a missing
    OpenGL library crashes the interpreter instead of raising)."""
    code = ("import numpy as np, pyvista as pv\n"
            "pl = pv.Plotter(off_screen=True)\n"
            "pl.add_points(pv.PolyData(np.random.rand(10, 3)))\n"
            "pl.render()\n")
    try:
        r = subprocess.run([sys.executable, "-c", code], capture_output=True, timeout=60)
        return r.returncode == 0
    except Exception:
        return False


def _hex_to_rgb(h):
    h = h.lstrip("#")
    return tuple(int(h[i:i + 2], 16) for i in (0, 2, 4))


def _plotly(scene: Scene, height: int):
    import plotly.graph_objects as go

    traces = []
    for layer in scene.layers:
        if layer[0] == "points":
            _, name, xyz, color, size, opacity = layer
            if not isinstance(color, str):
                color = [f"rgb({r},{g},{b})" for r, g, b in np.asarray(color)]
            traces.append(go.Scatter3d(x=xyz[:, 0], y=xyz[:, 1], z=xyz[:, 2], mode="markers", name=name,
                                       marker=dict(size=size, color=color, opacity=opacity, line=dict(width=0)),
                                       hoverinfo="skip"))
        else:
            _, name, nodes, edges, color, width = layer
            seg = np.full((len(edges) * 3, 3), np.nan)
            seg[0::3], seg[1::3] = nodes[edges[:, 0]], nodes[edges[:, 1]]
            traces.append(go.Scatter3d(x=seg[:, 0], y=seg[:, 1], z=seg[:, 2], mode="lines", name=name,
                                       line=dict(color=color, width=width), hoverinfo="skip",
                                       connectgaps=False))
    fig = go.Figure(traces)
    legend_title = f"{len(traces)} entries (scroll)" if len(traces) > 20 else ""
    axis = dict(backgroundcolor="white", gridcolor="#dddcd6", zerolinecolor="#dddcd6", color="#52514e")
    cam = dict(eye=dict(x=0, y=0, z=2.2), up=dict(x=0, y=1, z=0)) if scene.flat else None
    if scene.camera:
        cam = dict(scene.camera)
    if not scene.perspective or cam is not None:
        cam = dict(cam or {})
        cam["projection"] = dict(type="perspective" if scene.perspective else "orthographic")
    # fixed proportions of the box as well as fixed ranges: with "data" plotly derives the proportions from the
    # points drawn, so the box changed shape, and the perspective with it, whenever the layers changed
    ar = scene.proportions()
    shape = dict(aspectmode="data") if ar is None else dict(
        aspectmode="manual", aspectratio=dict(zip("xyz", map(float, ar * float(scene.zoom)))))
    ranges = [None, None, None]
    if scene.bounds is not None:
        # fixed axes: the extent given, widened to hold everything drawn. Without this the axes follow the
        # layers, and the same camera would look at another place after every change.
        lo, hi = scene.extent()
        pad = 0.02 * np.maximum(hi - lo, 1e-12)
        ranges = [[float(lo[k] - pad[k]), float(hi[k] + pad[k])] for k in range(3)]
    fig.update_layout(height=height, margin=dict(l=0, r=0, t=0, b=0), paper_bgcolor="white",
                      # the legend is a narrow window of fixed height beside the plot: with many structures it
                      # scrolls (mouse wheel or its bar) instead of growing over the view
                      legend=dict(orientation="v", x=0.86, xanchor="left", y=0.99, yanchor="top", maxheight=0.6,
                                  font=dict(size=11), itemsizing="constant", bgcolor="rgba(255,255,255,0.9)",
                                  bordercolor="#dddcd6", borderwidth=1, title=dict(text=legend_title, font=dict(size=11))),
                      scene=dict(camera=cam, domain=dict(x=[0.0, 0.85], y=[0.0, 1.0]), **shape,
                                 xaxis=dict(title=scene.labels[0], range=ranges[0], **axis),
                                 yaxis=dict(title=scene.labels[1], range=ranges[1], **axis),
                                 zaxis=dict(title=scene.labels[2] if len(scene.labels) > 2 else "", range=ranges[2], **axis)),
                      uirevision="keep")
    return fig


def _pyvista(scene: Scene):
    import pyvista as pv

    pl = pv.Plotter(off_screen=True)
    pl.set_background("white")
    for layer in scene.layers:
        if layer[0] == "points":
            _, name, xyz, color, size, opacity = layer
            cloud = pv.PolyData(xyz)
            if isinstance(color, str):
                pl.add_points(cloud, color=color, point_size=size + 1, opacity=opacity)
            else:
                cloud["rgb"] = np.asarray(color, np.uint8)
                pl.add_points(cloud, scalars="rgb", rgb=True, point_size=size + 1, opacity=opacity)
        else:
            _, name, nodes, edges, color, width = layer
            mesh = pv.PolyData(nodes)
            mesh.lines = np.c_[np.full(len(edges), 2), edges].ravel()
            pl.add_mesh(mesh, color=color, line_width=width)
    if scene.flat:
        pl.view_xy()
    else:
        pl.view_isometric()
    return pl


def render(scene: Scene, backend: str = "plotly", height: int = 640, pane=None, camera=(35.0, 25.0, 1.0)):
    """Return ``(panel pane, backend used)`` for the scene. An existing pane of the same backend
    can be passed as ``pane`` to be updated in place. ``camera`` = (azimuth, elevation, zoom) is
    used by the pyvista backend."""
    import panel as pn

    if backend == "auto":
        backend = "plotly"
    if backend == "pyvista":
        from io import BytesIO

        from PIL import Image

        pl = _pyvista(scene)
        pl.reset_camera()
        if not scene.flat:
            pl.camera.azimuth = camera[0] - 45.0
            pl.camera.elevation = camera[1] - 35.264
        pl.camera.zoom(camera[2])
        img = pl.screenshot(return_img=True, window_size=(1100, height))
        pl.close()
        buf = BytesIO()
        Image.fromarray(img).save(buf, format="PNG")
        if isinstance(pane, pn.pane.PNG):
            pane.object = buf.getvalue()
            return pane, backend
        return pn.pane.PNG(buf.getvalue(), sizing_mode="scale_width", max_width=1100), backend
    fig = _plotly(scene, height)
    if isinstance(pane, pn.pane.Plotly):
        pane.object = fig
        return pane, "plotly"
    return pn.pane.Plotly(fig, height=height, sizing_mode="stretch_width", config={"displaylogo": False}), "plotly"
