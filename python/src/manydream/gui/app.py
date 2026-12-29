"""Step-by-step browser GUI for the multi-manifold pipeline (Panel)."""
from __future__ import annotations

import argparse
import io
import pickle
import tempfile
import time
import traceback
import warnings
from pathlib import Path

import matplotlib

# The figures are drawn inside the server, never in a window. An interactive backend (Tk, Qt) must not be
# used here: its figures are created and freed in the server's threads, which ends in "main thread is not in
# main loop" and a crash. This has to be set before pyplot is imported anywhere.
matplotlib.use("Agg")

import numpy as np  # noqa: E402

import manydream  # noqa: E402
from manydream import datasets, viz  # noqa: E402
from manydream.gui.scene import Scene, pyvista_available, render, to_xyz  # noqa: E402
from manydream.preprocess import LAAT, MBMS, SAF, DensityFilter, DensityThin, Pipeline  # noqa: E402

STEPS = ["Data", "Features", "Preprocess", "Dimensionality", "Graphs", "AGTM", "Explore & export"]
STAGE_OF_STEP = {2: "preprocess", 3: "dimension", 4: "graphs", 5: "agtm"}
EXAMPLES = {
    "Three interlocked toroids (3-D)": lambda: datasets.make_three_toroids(scale=0.6, random_state=0),
    "Mixed manifolds D1 (3-D)": lambda: datasets.make_d1(random_state=0),
    "Three filaments (3-D)": lambda: datasets.make_filaments(random_state=0),
    "3-torus (4-D)": lambda: datasets.make_torus3(random_state=0),
    "Filament network, sparse ends (3-D)": lambda: datasets.make_filament_network(random_state=0),
}
EXAMPLE_R = {"Three interlocked toroids (3-D)": 0.1, "Mixed manifolds D1 (3-D)": 0.1,
             "Three filaments (3-D)": 0.1, "3-torus (4-D)": 1.5, "Filament network, sparse ends (3-D)": 0.1}
# Runs in the browser. While zooming with the wheel plotly reports the camera late (the one before the last
# notch, or older when scrolling fast), so the server would redraw from a camera the user has already left.
# This reports the camera actually shown once the wheel has been still for a moment.
WHEEL_CAMERA_JS = """
const find = (root) => { for (const e of root.querySelectorAll('*')) {
    if (e.classList && e.classList.contains('js-plotly-plot')) return e;
    if (e.shadowRoot) { const g = find(e.shadowRoot); if (g) return g; } } return null; };
const gd = find(document);
if (gd && !gd._manydreamWheel) {
  gd._manydreamWheel = true;
  let timer = null;
  gd.addEventListener('wheel', () => {
    clearTimeout(timer);
    let last = '', sent = '';
    const settle = () => {                      // the zoom glides on after the wheel stops: wait until it rests
      const s = gd._fullLayout && gd._fullLayout.scene && gd._fullLayout.scene._scene;
      if (!s) return;
      const cam = s.getCamera(), ar = gd._fullLayout.scene.aspectratio;
      const now = JSON.stringify([cam.eye, cam.center, ar]);
      if (now !== last) { last = now; timer = setTimeout(settle, 200); return; }
      // tell the server only: the plot itself is left alone, so the zoom in progress is not disturbed
      if (now !== sent) { sent = now; gd.emit('plotly_relayout', {'scene.camera': cam, 'scene.aspectratio': {x: ar.x, y: ar.y, z: ar.z}}); }
    };
    timer = setTimeout(settle, 250);
  }, {passive: true, capture: true});
}
"""
BALL = "Ball of the radius"      # layer: a wire ball with the radius of the step that is open
LOST = "Where points were lost"
LAYERS = ["Raw data", "Kept points (noisy)", "Diffused points", "Dimensionality index", "Graphs",
          "Attached points", "AGTM (fitted graph)", LOST, BALL]
# colours of the stages at which a point can be lost (manydream.results.STATUS)
STATUS_COLORS = ("#9bd3a5", "#8d8c86", "#8e44c9", "#e0a100", "#e03131", "#1c6fd6")
# radii that can be set per step: widget -> (default as a multiple of r, what the ball in the view is called)
RADII = {"w_f_rad": (0.5, "filter radius"), "w_la_rad": (0.7, "radius of the ants"), "w_saf_h": (0.3, "SAF kernel scale"),
         "w_mb_rad": (0.7, "MBMS radius"), "w_idx_r": (1.0, "radius of the dimensionality index"),
         "w_gr_r": (1.0, "radius of the graphs"), "w_ag_r": (1.0, "radius of the attached points")}


TABLE_SUFFIXES = (".csv", ".txt", ".dat", ".tsv", ".npy", ".npz", ".h5", ".hdf5", ".fits")


def _size(path) -> str:
    n = float(Path(path).stat().st_size)
    for unit in ("B", "kB", "MB", "GB"):
        if n < 1000 or unit == "GB":
            return f"{n:.0f} {unit}" if unit == "B" else f"{n:.1f} {unit}"
        n /= 1000


def suggest_radius(X, target: int = 30, sample: int = 2000, seed: int = 0) -> float:
    """Radius for which a typical point has about ``target`` neighbours."""
    X = np.ascontiguousarray(X, float)
    tree = manydream._core.KDTree(X)
    Q = X[np.random.default_rng(seed).choice(len(X), min(sample, len(X)), replace=False)]
    lo, hi = 0.0, float(np.linalg.norm(X.max(0) - X.min(0)))
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        if np.median(tree.radius_count(Q, mid)) < target:
            lo = mid
        else:
            hi = mid
    return float(f"{hi:.3g}")


def _colormap(values):
    """Sequential single-hue ramp (light to dark blue) as uint8 RGB."""
    v = np.asarray(values, float)
    lo, hi = np.nanquantile(v, 0.02), np.nanquantile(v, 0.98)
    t = np.clip((v - lo) / (hi - lo + 1e-300), 0, 1)[:, None]
    a, b = np.array([198, 219, 239.0]), np.array([8, 48, 107.0])
    return (a + t * (b - a)).astype(np.uint8)


def _score_colors(x, at=None):
    """Colours of filter scores: the ramp spans the scores above the lowest one, so that the kept points differ."""
    x = np.asarray(x, float)
    body = x[x > x.min()] if (x > x.min()).any() else x
    lo, hi = np.quantile(body, 0.02), np.quantile(body, 0.98)
    t = np.clip((np.asarray(x if at is None else at, float) - lo) / (hi - lo + 1e-300), 0, 1)[:, None]
    a, b = np.array([158, 202, 225.0]), np.array([8, 48, 107.0])
    return (a + t * (b - a)).astype(np.uint8)


class App:
    def __init__(self, path: str | None = None, backend: str = "plotly", max_display: int = 40000):
        import panel as pn

        self.pn = pn
        self.backend = "plotly" if backend == "auto" else backend
        self.max_display = max_display
        self.table = None
        self.columns: list[str] = []
        self.learner: manydream.MultiManifoldLearner | None = None
        self.X = None
        self.scaling = None
        self.source = ""
        self._build()
        if path:
            self.w_path.value = str(path)
            self._load_path()

    # ------------------------------------------------------------------ layout
    def _build(self):
        pn = self.pn
        W = pn.widgets
        self.status = pn.pane.HTML("", sizing_mode="stretch_width")
        self.alert = pn.pane.Alert("Load a data set to begin.", alert_type="info", sizing_mode="stretch_width")
        self.spinner = pn.indicators.LoadingSpinner(value=False, size=22, color="primary")

        # --- 1 data
        self.w_example = W.Select(name="Built-in example", options=list(EXAMPLES))
        self.b_example = W.Button(name="Load example", button_type="primary")
        self.b_browse = W.Button(name="Browse for a file…", button_type="primary")
        self.w_path = W.TextInput(name="or type its path", placeholder="/path/to/table.csv | .npy | .npz | .h5 | .fits")
        self.b_path = W.Button(name="Load file", button_type="default")
        # the window in which a file is chosen: the content of a folder of this machine
        self.fb_dir = W.TextInput(name="Folder", value=str(Path.cwd()), sizing_mode="stretch_width")
        self.fb_list = W.Select(name="Content (folders first; tables only)", options=[], size=16, sizing_mode="stretch_width")
        self.fb_up = W.Button(name="Up one folder", button_type="default", width=130)
        self.fb_home = W.Button(name="Home", button_type="default", width=80)
        self.fb_enter = W.Button(name="Open folder", button_type="default", width=120)
        self.fb_load = W.Button(name="Load this file", button_type="primary", width=140, disabled=True)
        self.fb_info = pn.pane.Markdown("")
        self._fb_entries = {}
        self.fb_dir.param.watch(lambda e: self._guard(self._fb_show, e.new), "value")
        self.fb_list.param.watch(lambda e: self._fb_select(), "value")
        self.fb_up.on_click(lambda e: self._guard(self._fb_show, str(Path(self.fb_dir.value).expanduser().parent)))
        self.fb_home.on_click(lambda e: self._guard(self._fb_show, str(Path.home())))
        self.fb_enter.on_click(lambda e: self._guard(self._fb_open))
        self.fb_load.on_click(lambda e: self._guard(self._fb_open))
        self.fb_cancel = W.Button(name="Cancel", button_type="default", width=90)
        self.fb_cancel.on_click(lambda e: setattr(self.fb_window, "open", False))
        self.fb_window = pn.layout.Modal(
            pn.pane.Markdown("**Choose a table** — click a folder and *Open folder* to look inside; click a file and "
                             "*Load this file*. Only folders and tables that can be read are listed "
                             "(" + ", ".join(TABLE_SUFFIXES) + ")."),
            self.fb_dir, pn.Row(self.fb_up, self.fb_home), self.fb_list, self.fb_info, pn.Row(self.fb_enter, self.fb_load, self.fb_cancel),
            open=False, show_close_button=True, background_close=True, width=640)
        self.b_browse.on_click(lambda e: self._guard(self._fb_start))
        self.w_upload = W.FileInput(accept=".csv,.txt,.dat,.tsv,.npy,.npz,.h5,.hdf5,.fits", multiple=False)
        self.data_info = pn.pane.Markdown("")
        self.data_preview = pn.pane.DataFrame(None, max_rows=8, sizing_mode="stretch_width")
        self.b_example.on_click(lambda e: self._guard(self._load_example))
        self.b_path.on_click(lambda e: self._guard(self._load_path))
        self.w_upload.param.watch(lambda e: self._guard(self._load_upload), "value")
        tab_data = pn.Column(
            pn.pane.Markdown("**1. Data** — choose a table of points: rows are points, columns are features."),
            self.w_example, self.b_example, pn.layout.Divider(),
            pn.pane.Markdown("**Your own table** (a file on the machine that runs the GUI; it is read from the disk)"),
            self.b_browse, pn.Row(self.w_path, pn.Column(pn.Spacer(height=18), self.b_path)),
            pn.Card(pn.pane.Markdown("Only when the GUI runs on another machine than the browser: the file is sent "
                                     "through the browser, which is slow and takes memory for large tables."),
                    self.w_upload, title="Upload through the browser instead", collapsed=True, sizing_mode="stretch_width"),
            self.data_info, self.data_preview, self.fb_window)

        # --- 2 features
        self.w_features = W.MultiChoice(name="Features to model", options=[], value=[])
        self.w_standardise = W.Checkbox(name="Standardise features (zero mean, unit variance)", value=False)
        self.w_r = W.FloatInput(name="Characteristic scale r", value=0.1, step=0.01, start=1e-12)
        self.b_suggest = W.Button(name="Suggest r", button_type="default")
        self.w_ax = [W.Select(name=f"{a} axis", options=[], width=110) for a in "xyz"]
        self.w_pca = W.Checkbox(name="Show principal components instead", value=False)
        self.w_colour = W.Select(name="Colour raw data by", options=["(none)"], value="(none)")
        self.b_features = W.Button(name="Apply features", button_type="primary")
        self.b_features.on_click(lambda e: self._guard(self._apply_features))
        self.b_suggest.on_click(lambda e: self._guard(self._suggest))
        self.w_r.param.watch(lambda e: self._on_r(), "value")
        for w in self.w_ax + [self.w_pca, self.w_colour]:
            w.param.watch(lambda e: self._guard(self.refresh_view), "value")
        tab_feat = pn.Column(
            pn.pane.Markdown("**2. Features** — pick the columns that span the space in which manifolds are "
                             "searched. Any number of features can be selected, and all of them are used in every "
                             "computation; the axes below only control the 3-D view. A newly loaded table starts "
                             "with its first three columns: add the others here if the structures live in more "
                             "dimensions, and remove columns that are labels or measured properties."),
            self.w_features, self.w_standardise, self.b_features, pn.layout.Divider(),
            pn.pane.Markdown("**Scale** — *r* is the radius of the local neighbourhoods used everywhere. It is the "
                             "physical size at which a structure is locally linear: the scale at which it can be "
                             "approximated by a flat patch of its own dimension (a segment for a curve, a piece of "
                             "plane for a surface). It has to be larger than the noise across the structures, and "
                             "small enough that a neighbourhood does not span their curvature or two separate "
                             "structures. Tick *Ball of the radius* under Layers to see its size in the view; in the "
                             "later steps the ball takes the radius of the step that is open."),
            pn.Row(self.w_r, pn.Column(pn.Spacer(height=18), self.b_suggest)), pn.layout.Divider(),
            pn.pane.Markdown("**View**"), pn.Row(*self.w_ax), self.w_pca, self.w_colour)

        # --- 3 preprocess
        self.w_thin = W.Checkbox(name="Thin over-dense regions first (for data whose density varies a lot)", value=False)
        self.w_thin_rad = W.FloatSlider(name="Thinning radius / r", start=0.2, end=2.0, step=0.05, value=1.0)
        self.w_thin_target = W.IntSlider(name="Thinning: points per ball to keep", start=5, end=200, value=30)
        self.w_filt = W.Select(name="Filter", options={"Density filter": "density", "LAAT ants (1-DREAM)": "laat", "None": "none"})
        self.w_diff = W.Select(name="Diffusion", options={"SAF": "saf", "MBMS (1-DREAM)": "mbms", "None": "none"})
        self.w_saf_h = W.FloatSlider(name="SAF kernel scale h", start=0.005, end=0.3, step=0.005, value=0.03)
        self.w_saf_mu = W.FloatSlider(name="SAF repulsion mu", start=0.0, end=0.49, step=0.01, value=0.3)
        self.w_saf_it = W.IntSlider(name="SAF iterations", start=1, end=40, value=10)
        self.w_mb_rad = W.FloatSlider(name="MBMS radius", start=0.01, end=0.3, step=0.005, value=0.07)
        self.w_mb_dim = W.IntSlider(name="MBMS: dimension of the structures (1 = filaments)", start=1, end=3, value=1)
        self.w_mb_it = W.IntSlider(name="MBMS iterations", start=1, end=20, value=5)
        self.w_f_rad = W.FloatSlider(name="Filter radius", start=0.01, end=0.3, step=0.005, value=0.05)
        self.w_f_min = W.IntSlider(name="Threshold: minimum points in the ball", start=1, end=60, value=6)
        self.w_f_mode = W.Select(name="Filter: keep", options={"core points": "core", "core + border points": "core+border"})
        self.w_la_rad = W.FloatSlider(name="LAAT radius of the ants", start=0.01, end=0.3, step=0.005, value=0.07)
        self.w_la_ants = W.IntSlider(name="LAAT: number of ants", start=10, end=500, step=10, value=100)
        self.w_la_epochs = W.IntSlider(name="LAAT: epochs", start=1, end=100, value=25)
        self.w_la_steps = W.IntSlider(name="LAAT: steps per epoch", start=10, end=1000, step=10, value=200)
        self.w_la_kappa = W.FloatSlider(name="LAAT: weight of alignment against pheromone", start=0.0, end=1.0, step=0.05, value=0.5)
        self.w_la_thr = W.FloatSlider(name="Threshold: log10 (pheromone / mean); automatic until the scores are computed",
                                       start=-8.0, end=2.0, step=0.02, value=0.0)
        self._pre_groups = {
            "thin": [self.w_thin_rad, self.w_thin_target],
            "saf": [self.w_saf_h, self.w_saf_mu, self.w_saf_it], "mbms": [self.w_mb_rad, self.w_mb_dim, self.w_mb_it],
            "density": [self.w_f_rad, self.w_f_min, self.w_f_mode],
            "laat": [self.w_la_rad, self.w_la_ants, self.w_la_epochs, self.w_la_steps, self.w_la_kappa, self.w_la_thr]}
        for w in (self.w_thin, self.w_filt, self.w_diff):
            w.param.watch(lambda e: self._show_pre_options(), "value")
        self.b_scores = W.Button(name="Compute filter scores", button_type="primary")
        self.b_scores.on_click(lambda e: self._guard(self._filter_scores))
        self.b_diffuse = W.Button(name="Run the diffusion", button_type="primary")
        self.b_diffuse.on_click(lambda e: self._guard(self._diffuse_then_filter))
        self.b_pre = W.Button(name="Apply the threshold and run the diffusion", button_type="primary")
        self.b_pre.on_click(lambda e: self._run_step(2))
        self.b_pre2 = W.Button(name="Apply the threshold", button_type="primary")
        self.b_pre2.on_click(lambda e: self._run_step(2))
        self.filter_info = pn.pane.Markdown("")
        self.fig_pre = pn.pane.Matplotlib(None, tight=True, dpi=90, sizing_mode="stretch_width")
        self._scores = None          # filter scores of the points, for the interactive choice of the threshold
        self._diffused = None        # (settings, state): the diffusion on which the density filter is previewed
        self._la_set = False         # the LAAT threshold was chosen on the slider (otherwise automatic, by Otsu's rule)
        self._preview = False        # the 3-D view shows the points that the current threshold keeps
        self._radii_set = {}         # radii as last set by the program (defaults), to tell them from radii moved by hand
        self._radii_reset = {}       # radius -> (value, time) of the last reset, to undo a clipped value reported by the page
        for w in (self.w_f_min, self.w_la_thr):
            w.param.watch(lambda e: self._guard(self._on_threshold), "value_throttled")
        self.w_f_mode.param.watch(lambda e: self._guard(self._on_threshold), "value")
        for w in (self.w_thin, self.w_thin_rad, self.w_thin_target, self.w_filt, self.w_f_rad, self.w_la_rad,
                  self.w_la_ants, self.w_la_epochs, self.w_la_steps, self.w_la_kappa):
            w.param.watch(lambda e: self._scores_stale(), "value")
        for w in (self.w_diff, self.w_saf_h, self.w_saf_mu, self.w_saf_it, self.w_mb_rad, self.w_mb_dim, self.w_mb_it):
            w.param.watch(lambda e: self._scores_stale() if self._filter_last() else None, "value")
        self.md_filter, self.md_diff = pn.pane.Markdown(""), pn.pane.Markdown("")
        self.col_filter = pn.Column(
            self.md_filter, self.w_filt, self.w_f_rad, self.w_f_mode, self.w_la_rad, self.w_la_ants, self.w_la_epochs,
            self.w_la_steps, self.w_la_kappa, self.b_scores, pn.layout.Divider(),
            self.w_f_min, self.w_la_thr, self.filter_info, self.b_pre2, self.fig_pre)
        self.col_diff = pn.Column(
            self.md_diff, self.w_diff, self.w_saf_h, self.w_saf_mu, self.w_saf_it, self.w_mb_rad, self.w_mb_dim, self.w_mb_it,
            self.b_diffuse, self.b_pre)
        self.pre_tabs = None
        self.pre_holder = pn.Column()
        self.w_filt.param.watch(lambda e: self._arrange_pre(), "value")
        tab_pre = pn.Column(
            pn.pane.Markdown("**3. Preprocess** — a **filter** removes background points and a **diffusion** moves the "
                             "rest towards the cores of the structures. The two sub-steps follow the order of the "
                             "method: the density filter works on the diffused points, so the diffusion comes first; "
                             "LAAT works on the raw points, so it comes first. Each part has its own radius; the "
                             "defaults are the usual fractions of the scale *r* of step 2."),
            self.w_thin, self.w_thin_rad, self.w_thin_target, self.pre_holder)
        self._arrange_pre()
        self._show_pre_options()

        # --- 4 dimensionality
        self.w_idx_r = W.FloatSlider(name="Radius of the neighbourhoods", start=0.01, end=0.3, step=0.005, value=0.1)
        self.w_gr_r = W.FloatSlider(name="Radius of the graphs (default: that of the dimensionality index)",
                                    start=0.01, end=0.3, step=0.005, value=0.1)
        self.w_ag_r = W.FloatSlider(name="Radius within which points are attached to a graph (default: that of the index)",
                                    start=0.01, end=0.3, step=0.005, value=0.1)
        self.w_idx_r.param.watch(lambda e: self._follow_index_radius(), "value")
        self.w_smooth = W.FloatSlider(name="Smoothing radius / radius of the neighbourhoods", start=0.0, end=5.0, step=0.1, value=1.0)
        for name in RADII:
            getattr(self, name).param.watch(lambda e, name=name: self._guard(self._on_radius, name), "value_throttled")
            getattr(self, name).param.watch(lambda e, name=name: self._keep_reset_radius(name, e.new), "value")
        self.w_idx_thin = W.Checkbox(name="Estimate the index on a thinned copy of the data, then carry it to all points",
                                     value=False)
        self.w_idx_rad = W.FloatSlider(name="Thinning radius / r (index only)", start=0.2, end=2.0, step=0.05, value=0.6,
                                       visible=False)
        self.w_idx_target = W.IntSlider(name="Points per ball to keep (index only)", start=5, end=200, value=30, visible=False)
        self.w_idx_weight = W.Checkbox(name="Weight neighbours by the inverse of their density", value=False)

        def _idx_opts(e=None):
            self.w_idx_rad.visible = self.w_idx_target.visible = bool(self.w_idx_thin.value)

        self.w_idx_thin.param.watch(_idx_opts, "value")
        self.b_dim = W.Button(name="Estimate dimensionality", button_type="primary")
        self.b_dim.on_click(lambda e: self._run_step(3))
        self.dim_info = pn.pane.Markdown("")
        self.fig_dim = pn.pane.Matplotlib(None, tight=True, dpi=90, sizing_mode="stretch_width")
        tab_dim = pn.Column(
            pn.pane.Markdown("**4. Dimensionality index** — local PCA in balls around each filtered and diffused "
                             "point gives it the dimension of the structure it lies on. The radius of the balls is "
                             "the scale at which the structures are taken to be locally linear (by default *r* of "
                             "step 2); tick the layer *Ball of the radius* to see it. Wider smoothing gives fewer, "
                             "larger structures; narrower smoothing keeps thin features. Where a dense structure "
                             "meets a sparse one, the dense one imposes its dimension on the neighbourhoods around "
                             "the junction: estimating the index on a thinned copy counters that while all points "
                             "are still used to build the graphs. The inverse-density weighting does the same "
                             "without discarding points, but can over-correct when the density varies a lot."),
            self.w_idx_r, self.w_smooth, self.w_idx_thin, self.w_idx_rad, self.w_idx_target, self.w_idx_weight,
            self.b_dim, self.dim_info, self.fig_dim)

        # --- 5 graphs
        self.w_graph = W.Select(name="Method", options={"Manifold crawling": "crawl", "Epsilon-graph (faster)": "epsilon"})
        self.w_dims = W.MultiChoice(name="Dimensions to extract", options=[], value=[])
        self.w_eta = W.FloatSlider(name="Step size eta (x radius)", start=0.3, end=1.0, step=0.05, value=0.75)
        self.w_beta = W.FloatSlider(name="Merge tolerance beta (x radius)", start=0.1, end=0.7, step=0.05, value=0.4)
        self.w_minnodes = W.IntInput(name="Minimum nodes per graph (0 = automatic)", value=0, start=0, description=(
            "Graphs with fewer nodes are discarded. Automatic is 2 x dimension + 2: 4 nodes for filaments, 6 for "
            "surfaces. Lower it to keep short pieces, raise it to remove small spurious graphs."))
        self.w_drop_empty = W.Checkbox(name="Discard graphs without attached points", value=False)
        self.drop_empty_row = pn.Row(self.w_drop_empty)
        self.w_runs = W.IntInput(
            name="Crawling runs (1 = single run)", value=1, start=1, end=200, description=(
                "One run of crawling depends on the random order of its starting points: a crawl that starts "
                "badly stays short, is discarded, and its points are not visited again. With more runs the "
                "crawling is repeated with other starting orders and graphs that partly overlap are merged "
                "into one. Use about 10 when structure is missing or changes from run to run. Crawling only."))
        self.w_bridge = W.FloatInput(
            name="Bridge gaps up to (x radius, 0 = off)", value=0.0, start=0.0, end=10.0, step=0.5, description=(
                "A crawl stops where the points thin out; what lies beyond a gap is often shorter than the "
                "minimum number of nodes and is lost. With a value above 0 the short pieces are kept and a "
                "free end of a graph is joined to the nearest node ahead of it in another piece, up to this "
                "distance; the minimum number of nodes is applied afterwards. About 2 closes the gaps of "
                "sparsely sampled filaments; larger values start to join separate structures. For "
                "filaments (dimension 1). Crawling only."))
        self.b_graph = W.Button(name="Extract graphs", button_type="primary")
        self.b_graph.on_click(lambda e: self._run_step(4))
        self.graph_table = pn.pane.DataFrame(None, sizing_mode="stretch_width", index=False,
                                             styles={"max-height": "340px", "overflow-y": "auto"})   # scrolls with many graphs
        self.loss_info = pn.pane.Markdown("", styles={"font-size": "12px"})
        tab_graph = pn.Column(
            pn.pane.Markdown("**5. Graphs** — crawling grows a graph skeleton along each structure of the chosen "
                             "dimension; each node has at most 2j edges. Dimensions up to the number of features "
                             "are offered; the highest one (structures that fill the whole space) is not ticked "
                             "by default. The radius is the size of the local "
                             "neighbourhoods in which the crawling fits a flat patch; it starts at the radius of "
                             "the dimensionality index and can be changed here."),
            self.w_graph, self.w_dims, self.w_gr_r, self.w_eta, self.w_beta, self.w_minnodes, self.drop_empty_row, self.w_runs, self.w_bridge,
            self.b_graph, self.loss_info, self.graph_table)

        # --- 6 agtm
        self.w_eps = W.IntSlider(name="Basis spacing epsilon (hops)", start=1, end=6, value=1)
        self.w_iter = W.IntSlider(name="Maximum EM iterations", start=1, end=300, value=100)
        self.w_degen = W.Select(name="If a component degenerates", options={
            "freeze it and continue": "freeze", "stop at the last healthy iteration": "stop", "raise an error": "raise"})
        self.w_zlo = W.FloatInput(name="zeta lower bound (0 = none)", value=0.0, start=0.0, width=180)
        self.w_zhi = W.FloatInput(name="zeta upper bound (0 = none)", value=0.0, start=0.0, width=180)
        self.w_bg = W.FloatSlider(name="Uniform background weight", start=0.0, end=0.9, step=0.05, value=0.0)
        self.b_agtm = W.Button(name="Fit density models", button_type="primary")
        self.b_agtm.on_click(lambda e: self._run_step(5))
        self.agtm_info = pn.pane.Markdown("", styles={"max-height": "260px", "overflow-y": "auto"})
        self.fig_agtm = pn.pane.Matplotlib(None, tight=True, dpi=90, sizing_mode="stretch_width")
        tab_agtm = pn.Column(
            pn.pane.Markdown("**6. Abstract GTM** — a mixture of manifold-aligned Gaussians is fitted on every "
                             "graph, using the noisy points around it: those closer to one of its nodes than the "
                             "radius below, which starts at the radius of the dimensionality index."),
            self.w_ag_r, self.w_eps, self.w_iter, self.w_degen, pn.Row(self.w_zlo, self.w_zhi), self.w_bg, self.b_agtm,
            self.agtm_info, self.fig_agtm)

        # --- 7 explore
        def tip(widget, text):
            """A widget with its explanation behind a "?" that opens on hovering or clicking."""
            if "description" in widget.param:
                widget.description = text
                return widget
            return pn.Row(widget, W.TooltipIcon(value=text), margin=0)

        self.w_manifold = W.Select(name="Manifold", options={"All": -1}, value=-1)
        self.w_quantity = W.Select(name="Quantity", options=["curvature"], value="curvature")
        self.fig_explore = pn.pane.Matplotlib(None, tight=True, dpi=90, sizing_mode="stretch_width")
        self.md_explore = pn.pane.Markdown("")
        self.w_manifold.param.watch(lambda e: self._guard(self._explore), "value")
        self.w_quantity.param.watch(lambda e: self._guard(self._explore), "value")
        # the two 1-DREAM views of a filament: each has its settings directly above its figure, over the 3-D view
        self.w_sv_auto = W.Checkbox(name="Draw both views as soon as a filament is selected", value=True)
        self.w_sv_vals = W.MultiChoice(name="Quantities", options=[], value=[], max_items=3, width=300)
        self.w_sv_fvals = W.MultiChoice(name="Quantities", options=[], value=[], max_items=3, width=300)
        self._sv_silent = False
        self.w_sv_rmax = W.FloatInput(name="Largest distance from the core", value=0.1, start=1e-12, width=200)
        self.w_sv_nrad = W.IntSlider(name="Radial bins", start=5, end=40, value=19, width=170)
        self.b_sv_prof = W.Button(name="Redraw the profile", button_type="primary", width=160)
        self.fig_sv_prof = pn.pane.Matplotlib(None, tight=True, dpi=90, sizing_mode="stretch_width")
        self.w_sv_side = W.FloatInput(name="Side of the plane", value=0.2, start=1e-12, width=150)
        self.w_sv_up = W.IntSlider(name="Points inserted between centres", start=0, end=10, value=5, width=200)
        self.w_sv_thick = W.FloatInput(name="Half thickness of the slab (0 = automatic)", value=0.0, start=0.0, width=250)
        self.b_sv_frames = W.Button(name="Recompute the frames", button_type="primary", width=170)
        self.w_sv_frame = W.IntSlider(name="Frame (position along the filament)", start=0, end=1, value=0, visible=False)
        self.fig_sv_frame = pn.pane.Matplotlib(None, tight=True, dpi=80, sizing_mode="stretch_width")
        self.dl_sv_movie = W.FileDownload(callback=self._dl_frames_movie, filename="comoving_frames.mp4",
                                          label="Download the frames as a movie", button_type="default", visible=False)
        self.sv_info = pn.pane.Markdown("")
        self._sv_frames = None
        self.b_sv_prof.on_click(lambda e: self._guard(self._sv_profile))
        self.b_sv_frames.on_click(lambda e: self._guard(self._sv_compute_frames))
        self.w_sv_vals.param.watch(lambda e: self._guard(self._sv_auto, "profile"), "value")
        self.w_sv_fvals.param.watch(lambda e: self._guard(self._sv_auto, "frames"), "value")
        self.w_sv_frame.param.watch(lambda e: self._guard(self._sv_show_frame), "value_throttled")
        self.drop_empty_row[:] = [tip(self.w_drop_empty, (
            "A graph is drawn on the diffused points. When the diffusion moved them far, no kept (noisy) point of the "
            "same dimension may lie within the graph radius of its nodes. Such a graph is kept and shown, but gets no "
            "density model in step 6 unless points lie within the radius used there. Tick this to remove these graphs."))]
        tip(self.w_manifold, "All: every fitted structure, with the convergence of their fits. One structure: it alone is "
                             "shown in the 3-D view, and the figure below shows a quantity on it.")
        tip(self.w_quantity, "What the figure below shows on the selected structure: its curvature, or the mean of a column "
                             "of the table. For a 1-D structure it is drawn against the position along it; for a higher "
                             "dimension, on the graph unfolded in its own dimension.")
        below = pn.Row(self.w_sv_vals, self.w_sv_rmax, tip(self.w_sv_nrad, "Number of bins in the distance from the core, "
                       "between 0 and the largest distance. More bins: finer, but noisier."),
                       pn.Column(pn.Spacer(height=18), self.b_sv_prof))
        tip(self.w_sv_vals, "Columns of the table (up to three) whose mean is shown in every cell of the profile. The first "
                            "panel always shows the number of points.")
        tip(self.w_sv_rmax, "How far from the core of the filament the profile reaches, in the units of the data. It starts "
                            "at the scale r.")
        tip(self.b_sv_prof, "The profile is redrawn by itself when its quantities change; press this after changing the "
                            "largest distance or the bins.")
        frames_row = pn.Row(self.w_sv_fvals, self.w_sv_side, tip(self.w_sv_up, "Planes added between two consecutive nodes of "
                            "the filament: more gives a smoother walk and takes longer."), self.w_sv_thick,
                            pn.Column(pn.Spacer(height=18), self.b_sv_frames))
        tip(self.w_sv_fvals, "Columns of the table (up to three) shown on the plane, next to the density of points and the "
                             "fitted model.")
        tip(self.w_sv_side, "Side of the square plane perpendicular to the filament, in the units of the data. It starts at "
                            "twice the scale r.")
        tip(self.w_sv_thick, "Points closer to the plane than this are shown on it. 0 chooses it from the spacing of the "
                             "planes. Increase it when the planes hold few points.")
        tip(self.b_sv_frames, "The frames are recomputed by themselves when their quantities change; press this after "
                              "changing the side, the inserted points or the thickness.")
        self.sv_profile_card = pn.Card(
            pn.pane.Markdown("Each quantity against the position along the filament (horizontal) and the distance from "
                             "its core (vertical)."), below, self.fig_sv_prof,
            title="Bi-dimensional profile of the selected filament", collapsible=True, sizing_mode="stretch_width")
        self.sv_frames_card = pn.Card(
            pn.pane.Markdown("The quantities, the density of points and the fitted model on a plane perpendicular to the "
                             "filament; the slider moves the plane along it."), frames_row, self.sv_info,
            self.w_sv_frame, self.fig_sv_frame,
            self.dl_sv_movie, title="Co-moving frames of the selected filament", collapsible=True, sizing_mode="stretch_width")
        self.sv_box = pn.Column(
            pn.pane.Markdown("**Views of a filament (1-DREAM)** — this structure is 1-D, so two more views are available. "
                             "They are on the right, above the 3-D view, each with its own settings directly above its "
                             "figure."),
            tip(self.w_sv_auto, "Ticked: both views are drawn when a filament is selected and redrawn when their quantities "
                                "change. Unticked: nothing is computed until a button is pressed (useful for large data)."),
            visible=False)
        self.sv_figures = pn.Column(self.sv_profile_card, self.sv_frames_card, sizing_mode="stretch_width", visible=False)

        # downloads through the browser, each with what it contains, and saving to a folder for large data
        self.exports = {
            "viewer": ("manydream_viewer.html", "Interactive viewer (HTML)",
                       "One page that opens in any browser without this app: the data and the structures in 3-D, every "
                       "structure's unfolded graph, all structures together, outliers, and the columns that were not "
                       "modelled as colours. Building it can take a few minutes."),
            "script": ("manydream_session.py", "Python script",
                       "The session as code: running it repeats these steps with these settings on the same table."),
            "model": ("manydream_model.pkl", "Fitted model (pickle)",
                      "The fitted learner, to load again in Python with pickle.load: the graphs, the density models and "
                      "the data."),
            "labels": ("manydream_labels.csv", "Per-point results (CSV)",
                       "One row per point: whether the filter kept it, its dimensionality index, the structure it belongs "
                       "to (-1: none), and the modelled features. Structures are numbered by dimension, then from the "
                       "one with most points to the one with fewest: the same numbers as in the *Manifold* list above, "
                       "the membership file and the skeletons. A point near several structures gets the one whose "
                       "model gives it the highest density; a point the filter removed, or farther from every graph "
                       "than the radius of step 6, gets -1. The last column, status, says where the point ended: "
                       "0 in a structure, 1 removed by the filter, 2 no dimensionality index, 3 its dimension was not "
                       "extracted, 4 crawling grew a graph there but it stayed below the minimum number of nodes, "
                       "5 no graph reached it."),
            "diffused": ("manydream_diffused.csv", "Diffused points (CSV)",
                         "One row per point that the filter kept: its row in the table (the same numbering as in the "
                         "per-point results), its dimensionality index, the structure it belongs to (-1: none), and "
                         "its position after the diffusion of step 3, in the units of the table. These are the points "
                         "on which the index was estimated and the graphs were grown."),
            "membership": ("manydream_membership.csv", "Membership probabilities (CSV)",
                           "One row per point: the structure it most probably belongs to, the probability that it is on "
                           "a structure and that it is background, then the probabilities per structure in the layout "
                           "chosen below."),
            "skeleton": ("manydream_skeleton.zip", "Skeletons: nodes and edges (CSV)",
                         "For every structure, the positions of the nodes of its graph and the list of its edges."),
            "summary": ("manydream_summary.png", "Summary figure (PNG)",
                        "One figure with the data, the dimensionality index, the graphs and the fitted models."),
        }
        rows = []
        for key, (fname, label, text) in self.exports.items():
            dl = W.FileDownload(callback=lambda key=key: self._download(key), filename=fname, label=label, width=300,
                                button_type="primary" if key == "viewer" else "default")
            setattr(self, {"membership": "dl_member"}.get(key, f"dl_{key}"), dl)
            rows.append(pn.Column(dl, pn.pane.Markdown(text, margin=(-6, 10, 6, 10), styles={"font-size": "12px", "color": "#52514e"},
                                                       width=400), margin=0))
        self.w_member = W.Select(name="Layout of the membership file", width=300, value="auto", options={
            "Automatic (full up to 50 structures)": "auto", "Compact: the most probable structures": "compact",
            "Full table: one column per structure": "wide"})
        tip(self.w_member, "Full table: one column per structure; the file grows with points x structures and nearly all of "
                           "its cells are zero. Compact: for every point its most probable structures (as many as set below) "
                           "and their probabilities, with the log density; its size does not depend on the number of "
                           "structures. "
                           "Either way the file is computed and written a block of points at a time.")
        self.w_member_top = W.IntInput(name="Compact: structures kept per point", value=3, start=1, end=50, width=300)
        tip(self.w_member_top, "How many of its most probable structures are written for every point (structure_1, p_1, "
                               "structure_2, p_2, ...). A point at a crossing of several structures needs more than one "
                               "inside a single filament. The column p_other of the file is the probability on the "
                               "structures that were not written: if it is 0 everywhere, nothing was lost. After saving "
                               "to the folder, the list of saved files reports its largest value; if it is not "
                               "negligible, raise this number and save again.")
        self.w_member_top.param.watch(lambda e: self._guard(self._export_notes), "value")
        self.member_note = pn.pane.Markdown("", margin=(-4, 10, 6, 10), styles={"font-size": "12px", "color": "#52514e"}, width=400)
        rows.insert(list(self.exports).index("membership") + 1, pn.Column(self.w_member, self.w_member_top, self.member_note, margin=0))
        self.large_note = pn.pane.Alert("", alert_type="warning", visible=False)
        self.w_member.param.watch(lambda e: self._guard(self._export_notes), "value")
        self.w_out = W.TextInput(name="Folder on this machine", value=str(Path.cwd() / "manydream_output"))
        self.w_out_what = W.CheckBoxGroup(options={v[1]: k for k, v in self.exports.items()}, value=list(self.exports))
        self.w_viewer_max = W.IntInput(name="Viewer: at most this many points (0 = all)", value=0, start=0, step=50000, width=260)
        tip(self.w_viewer_max, "The size of the viewer page and the memory to build and to open it grow with the number of "
                               "points. With a limit, the page shows a random sample of the points; the structures are "
                               "fitted on all of them.")
        self.b_save = W.Button(name="Save the ticked items to the folder", button_type="primary")
        self.b_save.on_click(lambda e: self._guard(self._save_to_folder))
        self.save_info = pn.pane.Markdown("")
        tab_exp = pn.Column(
            pn.pane.Markdown("**7. Explore & export** — select a manifold to isolate it in the view. The figure below "
                             "shows a quantity on it: along the filament for a 1-D manifold, on the unfolded graph for "
                             "higher dimensions."),
            self.w_manifold, self.w_quantity, self.md_explore, self.fig_explore, self.sv_box, pn.layout.Divider(),
            pn.pane.Markdown("**Download** — each button builds one file and hands it to the browser."), self.large_note, *rows,
            pn.layout.Divider(),
            pn.pane.Markdown("**Large data: save to a folder instead** — the files are written directly to the disk of "
                             "the machine that runs the GUI, one after the other. Nothing passes through the browser, "
                             "which is what takes most memory in a download."),
            self.w_out, self.w_out_what, self.w_viewer_max, self.b_save, self.save_info)

        # every step keeps to the width of the left column, so that nothing runs under the 3-D view
        def fit(obj):
            if isinstance(obj, (pn.pane.Markdown, pn.pane.Alert)) and obj.width is None:
                obj.sizing_mode = "stretch_width"
            for child in getattr(obj, "objects", []) if isinstance(obj, pn.layout.ListPanel) else []:
                fit(child)

        steps = [tab_data, tab_feat, tab_pre, tab_dim, tab_graph, tab_agtm, tab_exp]
        for t in steps:
            t.width = 450
            fit(t)
        self.tabs = pn.Tabs(*[(f"{k + 1}. {n}", t) for k, (n, t) in enumerate(zip(STEPS, steps))],
            tabs_location="left", dynamic=False, width=590)
        self.tabs.param.watch(lambda e: self._guard(self._on_tab), "active")

        self.w_layers = W.CheckBoxGroup(name="Layers", options=LAYERS, value=["Raw data"], inline=True)
        self.w_layers.param.watch(lambda e: self._guard(self.refresh_view), "value")
        self.view_holder = pn.Column(pn.pane.Markdown("*The 3-D view appears here once data are loaded.*"),
                                     sizing_mode="stretch_width", min_height=640)
        self.summary = pn.pane.Markdown("", sizing_mode="stretch_width", styles={"max-height": "420px", "overflow-y": "auto"})
        self.backend_note = pn.pane.Markdown("", styles={"color": "#52514e", "font-size": "11px"})
        self.w_az = W.IntSlider(name="Azimuth", start=-180, end=180, step=5, value=35, width=220)
        self.w_el = W.IntSlider(name="Elevation", start=-85, end=85, step=5, value=25, width=220)
        self.w_zoom = W.FloatSlider(name="Zoom", start=0.5, end=6.0, step=0.1, value=1.0, width=220)
        for w in (self.w_az, self.w_el, self.w_zoom):
            w.param.watch(lambda e: self._guard(self.refresh_view), "value_throttled")
        self._cams, self._zooms, self._base_ar, self._ball_at, self._frame = {}, {}, {}, {}, None
        self.w_keep_view = W.Checkbox(name="Keep my view when something changes", value=True)
        self.w_perspective = W.Checkbox(name="Perspective", value=True)
        self.w_perspective.param.watch(lambda e: self._guard(self.refresh_view), "value")
        self.b_reset_view = W.Button(name="Reset the view", button_type="default", width=120)
        self.b_reset_view.on_click(lambda e: self._guard(self._reset_view))
        self.w_keep_view.param.watch(lambda e: self._guard(self.refresh_view), "value")
        self.view_row = pn.Row(
            self.w_keep_view, W.TooltipIcon(value=(
                "Ticked: after rotating, zooming or moving the 3-D view, it stays where you left it when a parameter, a "
                "layer or a step changes, so one region can be followed through the changes. The axes keep the extent "
                "of the whole data set. Unticked: every change shows the whole scene again. Reset the view goes back "
                "to the whole scene once.")), self.w_perspective, W.TooltipIcon(value=(
                "Ticked: near things look larger than far ones, which gives depth. Unticked: a parallel projection, in "
                "which sizes do not depend on the distance, so lengths can be compared across the view and nothing "
                "changes apparent size when the view is redrawn.")), self.b_reset_view, visible=self.backend != "pyvista")
        self.cam_row = pn.Row(self.w_az, self.w_el, self.w_zoom, visible=self.backend == "pyvista")
        right = pn.Column(pn.Row(pn.pane.Markdown("**Layers**"), self.w_layers), self.view_row, self.cam_row, self.sv_figures, self.view_holder,
                          self.backend_note, self.summary, sizing_mode="stretch_width")
        self.root = pn.Column(
            pn.Row(pn.pane.Markdown("## MANY-DREAM — noisy multi-manifold learning"), pn.Spacer(), self.spinner),
            self.status, self.alert, pn.Row(self.tabs, right, sizing_mode="stretch_width"),
            sizing_mode="stretch_width")
        # a figure that a pane no longer shows is closed: otherwise pyplot keeps every figure ever drawn
        def close_old(event):
            import matplotlib.pyplot as plt
            from matplotlib.figure import Figure

            if isinstance(event.old, Figure) and event.old is not event.new:
                plt.close(event.old)

        for pane in vars(self).values():
            if isinstance(pane, pn.pane.Matplotlib):
                pane.param.watch(close_old, "object")
        self._update_status()

    def layout(self):
        return self.root

    # ------------------------------------------------------------------ helpers
    def _say(self, text, kind="info"):
        self.alert.object = text
        self.alert.alert_type = kind

    def _guard(self, fn, *a):
        """Run a callback, reporting errors in the page instead of the server log only."""
        self.spinner.value = True
        try:
            with warnings.catch_warnings(record=True) as caught:
                warnings.simplefilter("always")
                out = fn(*a)
            notes = [str(w.message) for w in caught if issubclass(w.category, manydream.DegenerateModelWarning)]
            if notes and self.alert.alert_type != "danger":
                self._say(self.alert.object + "<br>Note: " + " | ".join(dict.fromkeys(notes)), "warning")
            return out
        except Exception as exc:  # noqa: BLE001 - shown to the user
            traceback.print_exc()
            self._say(f"**{type(exc).__name__}**: {exc}", "danger")
        finally:
            self.spinner.value = False

    def _done(self) -> int:
        """Number of completed steps (0..7)."""
        if self.table is None:
            return 0
        if self.learner is None:
            return 1
        return 2 + self.learner._done

    def _update_status(self):
        done = self._done()
        chips = []
        for k, name in enumerate(STEPS):
            if k < done or (k == 6 and done >= 6):
                bg, fg, mark = "#e6f4ea", "#0b5a0b", "✓ "
            elif k == done:
                bg, fg, mark = "#e8f0fc", "#17457f", "▶ "
            else:
                bg, fg, mark = "#f1f0ec", "#52514e", ""
            chips.append(f'<span style="background:{bg};color:{fg};padding:3px 10px;border-radius:12px;'
                         f'font-size:12px;margin-right:6px;white-space:nowrap">{mark}{k + 1}. {name}</span>')
        self.status.object = '<div style="line-height:2">' + "".join(chips) + "</div>"
        self.summary.object = ("```\n" + self.learner.summary() + "\n```") if self.learner is not None else ""

    # ------------------------------------------------------------------ data
    def _set_table(self, A, names, source, r=None):
        self._cams.clear()                                 # another data set: another view
        self._zooms.clear()
        self._ball_at.clear()
        A = np.asarray(A, float)
        ok = np.isfinite(A).all(1)
        dropped = int((~ok).sum())
        A = A[ok]
        if len(A) < 10:
            raise ValueError("the table has fewer than 10 complete rows")
        self.table, self.columns, self.source = A, list(names), source
        self.learner = None
        import pandas as pd

        self.data_preview.object = pd.DataFrame(A[:8], columns=self.columns).round(4)
        self.data_info.object = (f"**{source}**: {len(A):,} rows, {A.shape[1]} columns"
                                 + (f" ({dropped:,} rows with missing values dropped)" if dropped else ""))
        self.w_features.options = self.columns
        self.w_features.value = self.columns[:min(3, len(self.columns))] if r is None else self.columns
        self.w_colour.options = ["(none)"] + self.columns
        self.w_colour.value = "(none)"
        self.w_quantity.options = ["curvature"] + self.columns
        self._apply_features(r=r)
        self._say(f"Loaded {len(A):,} points. Check the features and the scale *r* in step 2, then run the "
                  "steps in order.", "success")

    def _load_example(self):
        name = self.w_example.value
        ds = EXAMPLES[name]()
        self._set_table(ds.X, [f"x{k + 1}" for k in range(ds.X.shape[1])], name, r=EXAMPLE_R[name])

    def _load_path(self):
        path = Path(self.w_path.value.strip()).expanduser()
        if not path.is_file():
            raise FileNotFoundError(f"no such file: {path}")
        A, names = manydream.io.load_table(path)
        self._set_table(A, names, path.name)

    # ------------------------------------------------------------------ the window in which a file is chosen
    def _fb_start(self):
        start = Path(self.w_path.value.strip()).expanduser() if self.w_path.value.strip() else Path(self.fb_dir.value)
        self._fb_show(str(start.parent if start.is_file() else start))
        self.fb_window.open = True

    def _fb_show(self, folder: str):
        """List the folders and the readable tables of ``folder``."""
        d = Path(str(folder).strip() or ".").expanduser()
        if not d.is_dir():
            d = d.parent if d.parent.is_dir() else Path.cwd()
        d = d.resolve()
        try:
            items = sorted(d.iterdir(), key=lambda p: p.name.lower())
        except PermissionError:
            self.fb_info.object = f"*No permission to read {d}.*"
            return
        dirs = [p for p in items if p.is_dir() and not p.name.startswith(".")]
        files = [p for p in items if p.is_file() and p.suffix.lower() in TABLE_SUFFIXES]
        self._fb_entries = {f"[folder]  {p.name}": p for p in dirs}
        self._fb_entries.update({f"{p.name}    ({_size(p)})": p for p in files})
        if str(d) != self.fb_dir.value:
            self.fb_dir.value = str(d)                     # comes back here once, with the same folder
        names = list(self._fb_entries)
        self.fb_list.param.update(options=names, value=names[0] if names else None)
        self._fb_count = f"{len(dirs)} folder{'s' if len(dirs) != 1 else ''}, {len(files)} table{'s' if len(files) != 1 else ''}"
        self._fb_select()                                  # the first entry is highlighted: the buttons act on it

    def _fb_select(self):
        p = self._fb_entries.get(self.fb_list.value)
        self.fb_load.disabled = p is None or not p.is_file()
        self.fb_enter.disabled = p is None or not p.is_dir()
        self.fb_info.object = getattr(self, "_fb_count", "") + (f" · selected: `{p.name}`" if p is not None else "")

    def _fb_open(self):
        p = self._fb_entries.get(self.fb_list.value)
        if p is None:
            raise ValueError("click a folder or a file in the list first")
        if p.is_dir():
            self._fb_show(str(p))
            return
        self.w_path.value = str(p)
        self.fb_window.open = False
        self._load_path()

    def _load_upload(self):
        if not self.w_upload.value:
            return
        suffix = Path(self.w_upload.filename or "upload.csv").suffix
        with tempfile.NamedTemporaryFile(suffix=suffix, delete=False) as fh:
            fh.write(self.w_upload.value)
        try:
            A, names = manydream.io.load_table(fh.name)
        finally:
            Path(fh.name).unlink(missing_ok=True)
        self._set_table(A, names, self.w_upload.filename or "upload")

    # ------------------------------------------------------------------ features
    def _apply_features(self, r=None):
        if self.table is None:
            raise ValueError("load a data set first")
        feats = list(self.w_features.value)
        if len(feats) < 2:
            raise ValueError("select at least two features")
        cols = [self.columns.index(f) for f in feats]
        X = self.table[:, cols].copy()
        self.scaling = None
        if self.w_standardise.value:
            mu, sd = X.mean(0), X.std(0)
            sd[sd == 0] = 1.0
            X = (X - mu) / sd
            self.scaling = (mu, sd)
        self.X = np.ascontiguousarray(X)
        self.feature_names = feats
        if r is None:
            r = suggest_radius(self.X)
        self.learner = manydream.MultiManifoldLearner(r=r, random_state=0).set_data(self.X)
        self._r_silent = True
        self.w_r.value = r
        self.w_r.step = float(f"{r / 10:.1g}")
        self._r_silent = False
        self._reset_radii(r)
        for k, w in enumerate(self.w_ax):
            w.options = feats + (["(none)"] if k == 2 else [])
            w.value = feats[k] if k < len(feats) else "(none)"
        d = len(feats)
        self.w_dims.options = list(range(1, d + 1))
        self.w_dims.value = list(range(1, d))
        self.w_layers.value = ["Raw data"]
        self.w_manifold.options = {"All": -1}
        self.refresh_view()
        self._update_status()

    def _suggest(self):
        if self.X is None:
            raise ValueError("load a data set first")
        self.w_r.value = suggest_radius(self.X)
        self._say(f"Suggested r = {self.w_r.value:g}: a typical point has about 30 neighbours within it. "
                  "Treat it as a starting point.", "info")

    def _on_r(self):
        if self.learner is None or getattr(self, "_r_silent", False):
            return
        if self.w_r.value and self.w_r.value > 0 and self.w_r.value != self.learner.r:
            self.learner.set_params(r=float(self.w_r.value))
            self._reset_radii(float(self.w_r.value))
            self._update_status()
            self._guard(self.refresh_view)

    # ------------------------------------------------------------------ pipeline
    def _show_pre_options(self):
        on = {"thin": bool(self.w_thin.value), "saf": self.w_diff.value == "saf", "mbms": self.w_diff.value == "mbms",
              "density": self.w_filt.value == "density", "laat": self.w_filt.value == "laat"}
        for key, widgets in self._pre_groups.items():
            for w in widgets:
                w.visible = on[key]

    def _steps(self, thin):
        """Preprocessing steps as (object, code) pairs; ``thin`` is None or (radius factor, target)."""
        code = lambda cls, kw: cls.__name__ + "(" + ", ".join(f"{k}={v!r}" for k, v in kw.items()) + ")"  # noqa: E731
        out = []

        def add(cls, **kw):
            out.append((cls(**kw), code(cls, kw)))

        if thin is not None:
            add(DensityThin, radius_factor=thin[0], target=thin[1], random_state=0)
        if not self._filter_last():                       # LAAT works on the raw points
            for cls, kw in self._filter_step():
                add(cls, **kw)
        for cls, kw in self._diffusion_step():
            add(cls, **kw)
        if self._filter_last():                           # the density filter works on the diffused points
            for cls, kw in self._filter_step():
                add(cls, **kw)
        return out

    def _filter_last(self) -> bool:
        """True when the filter runs after the diffusion (the density filter)."""
        return self.w_filt.value == "density"

    def _arrange_pre(self):
        """Order and wording of the two sub-steps for the chosen filter."""
        last = self._filter_last()
        self._filter_tab = 1 if last else 0
        self.md_filter.object = (
            "The density filter keeps the points whose ball holds at least a minimum number of points, both among the raw "
            "and among the diffused points. Move the threshold: the view shows the diffused points that would be kept, "
            "coloured by their count, and the histogram shows where the threshold cuts. The ball in the view has the "
            "radius being set." if last else
            "LAAT lets ants walk along aligned structures; points with little pheromone are removed (the 1-DREAM filter, "
            "best suited to filaments). **Compute the scores**, then move the threshold: the view shows only the points "
            "that would be kept, coloured by their pheromone, and the histogram shows where the threshold cuts."
            if self.w_filt.value == "laat" else "No filter: every point is passed on.")
        self.md_diff.object = (
            "The diffusion moves the points towards the cores of the structures: SAF (the default) or MBMS (mean shift "
            "across the local tangent, the 1-DREAM step). " + (
                "**Run the diffusion**; the density filter of 3b is then set on its result." if last else
                "The button applies the threshold of 3a and then the diffusion." if self.w_filt.value == "laat" else
                "The button runs it on all points."))
        self.b_scores.visible = self.w_filt.value != "none"
        self.b_diffuse.visible = self.b_pre2.visible = last
        self.b_pre.visible = not last
        self.b_pre.name = "Apply the threshold and run the diffusion" if self.w_filt.value == "laat" else "Run the diffusion"
        tabs = [("Filter", self.col_filter), ("Diffusion", self.col_diff)]
        if last:
            tabs.reverse()
        # a new strip of tabs: reordering one in place leaves stale titles in the page
        self.pre_tabs = self.pn.Tabs(*[(f"3{'ab'[k]}. {name}", col) for k, (name, col) in enumerate(tabs)], dynamic=False)
        self.pre_tabs.param.watch(lambda e: self._guard(self._on_pre_tab), "active")
        self.pre_holder[:] = [self.pre_tabs]

    def _diffusion_step(self):
        """The diffusion as [(class, keyword arguments)]; empty without a diffusion."""
        if self.w_diff.value == "saf":
            return [(SAF, dict(radius=self.w_saf_h.value, mu=self.w_saf_mu.value, n_iter=self.w_saf_it.value))]
        if self.w_diff.value == "mbms":
            return [(MBMS, dict(radius=self.w_mb_rad.value, dim=self.w_mb_dim.value, n_iter=self.w_mb_it.value))]
        return []

    def _diffuse_then_filter(self):
        """Run the diffusion, score its result for the density filter and open the filter sub-step."""
        self._scores = None
        self._filter_scores()
        self.pre_tabs.active = self._filter_tab

    def _filter_step(self):
        """The filter as [(class, keyword arguments)]; empty without a filter."""
        if self.w_filt.value == "laat":
            return [(LAAT, dict(radius=self.w_la_rad.value, n_ants=self.w_la_ants.value, n_epochs=self.w_la_epochs.value,
                                n_steps=self.w_la_steps.value, kappa=self.w_la_kappa.value,
                                threshold=float(f"{10.0 ** self.w_la_thr.value:.4g}") if self._la_set else "otsu"))]
        if self.w_filt.value == "density":
            return [(DensityFilter, dict(radius=self.w_f_rad.value, min_points=self.w_f_min.value, mode=self.w_f_mode.value))]
        return []

    def _follow_index_radius(self):
        """The graphs and the density models use the radius of the dimensionality index unless changed afterwards."""
        v = self.w_idx_r.value
        self._radii_set.update(w_gr_r=v, w_ag_r=v)         # recorded first: setting a slider reports it as moved at once
        self.w_gr_r.value = self.w_ag_r.value = v

    def _keep_reset_radius(self, name: str, value: float):
        """When the range of a slider changes together with its value, the page may apply the value first, clip it to
        the old range and report the clipped value back. Shortly after a reset, such a value is replaced by the intended one."""
        if self._clipped_by_page(name, value):
            getattr(self, name).value = self._radii_reset[name][0]

    def _clipped_by_page(self, name: str, value: float) -> bool:
        """True if ``value`` is the intended value of a just-reset slider pushed to an end of its old range."""
        want, when, old = self._radii_reset.get(name, (None, 0.0, (0.0, 0.0)))
        return (want is not None and time.monotonic() - when < 5.0 and abs(float(value) - want) > 1e-12
                and any(abs(float(value) - b) < 1e-9 for b in old))

    def _reset_radii(self, r: float):
        """Give the radii of the steps their usual values for the scale ``r`` (step 2)."""
        for name, (factor, _) in RADII.items():
            step = float(f"{r / 50:.1g}")
            self._radii_set[name] = float(f"{factor * r:.3g}")       # recorded first: setting a slider reports it as moved at once
            w = getattr(self, name)
            self._radii_reset[name] = (self._radii_set[name], time.monotonic(), (float(w.start), float(w.end)))
            getattr(self, name).param.update(start=step, end=float(f"{3 * r:.3g}"), step=step, value=self._radii_set[name])
        self._scores_stale()

    # ------------------------------------------------------------------ interactive choice of the threshold
    def _scores_stale(self):
        self._la_set = False
        self._diffused = None
        if self._scores is not None:
            self._scores = None
            self._preview = False
            self.filter_info.object = "*The filter settings changed: compute the scores again.*"

    def _filter_scores(self):
        """Score of every point for the chosen filter (after the optional thinning), kept for the threshold slider."""
        from manydream._util import build_tree
        from manydream.preprocess import PreprocessResult, _otsu

        if self.learner is None:
            raise ValueError("load a data set and apply the features first")
        kind = self.w_filt.value
        if kind == "none":
            self._scores, self._preview = None, False
            self.filter_info.object = "No filter: every point is passed to the diffusion."
            self.fig_pre.object = None
            self.refresh_view()
            return
        state = PreprocessResult.initial(self.X)
        if self.w_thin.value:
            state = DensityThin(radius_factor=self.w_thin_rad.value, target=self.w_thin_target.value,
                                random_state=0).apply(state, float(self.learner.r))
        P, extra = state.noisy, {}
        if kind == "density":                             # as DensityFilter: counts among the raw and the diffused points
            key = repr((self.w_thin.value, self.w_thin_rad.value, self.w_thin_target.value, self._diffusion_step()))
            if self._diffused is None or self._diffused[0] != key:
                for cls, kw in self._diffusion_step():
                    state = cls(**kw).apply(state, float(self.learner.r))
                self._diffused = (key, state)
            state = self._diffused[1]
            rad, tree = float(self.w_f_rad.value), build_tree(state.diffused)
            v = np.minimum(build_tree(state.noisy).radius_count(state.noisy, rad),
                           tree.radius_count(state.diffused, rad)).astype(float)
            P, extra = state.diffused, dict(tree=tree, radius=rad)
            self.w_f_min.param.update(end=int(max(v.max(), self.w_f_min.value, 2)))
        else:
            cls, kw = self._filter_step()[0]
            v = cls(**kw).pheromone(P, float(self.w_la_rad.value))
            mean = float(v.mean())
            auto = float(np.exp(_otsu(np.log(v))) / mean) if v.max() > v.min() else 1.0
            lo, hi = float(np.log10(v.min() / mean)), float(np.log10(v.max() / mean))
            self.w_la_thr.param.update(start=float(np.floor(lo * 10) / 10 - 0.5), end=float(np.ceil(hi * 10) / 10), step=0.02,
                                       value=float(np.round(np.log10(auto), 2)))
            self._la_set = True
        self._scores = dict(kind=kind, values=v, points=P, mean=float(v.mean()), **extra)
        self._show_threshold()
        self._say("Diffusion done and scores computed. Move the threshold in 3b: the view shows the diffused points "
                  "that are kept. Then apply the threshold." if kind == "density" else
                  "Scores computed. Move the threshold in 3a: the view shows the points that are kept. "
                  "Then go to 3b and run the diffusion.", "success")

    def _threshold(self):
        """(threshold in the units of the scores, mask of the kept points)."""
        sc = self._scores
        if sc["kind"] == "density":
            thr = float(self.w_f_min.value)
            keep = sc["values"] >= thr
            if self.w_f_mode.value == "core+border":      # also the points within the radius of a core point
                keep = sc["tree"].radius_any(sc["points"], sc["radius"], keep.astype(np.uint8)).astype(bool)
            return thr, keep
        thr = float(f"{10.0 ** self.w_la_thr.value:.4g}") * sc["mean"]
        return thr, sc["values"] > thr

    def _on_threshold(self):
        if self._scores is not None:
            self._show_threshold()

    def _show_threshold(self, preview: bool = True):
        import matplotlib.pyplot as plt

        sc = self._scores
        thr, keep = self._threshold()
        v, logs = sc["values"], sc["kind"] == "laat"
        x = np.log10(np.maximum(v, 1e-300)) if logs else v
        t = np.log10(max(thr, 1e-300)) if logs else thr - 0.5
        edges = (np.linspace(x.min(), x.max() + 1e-12, 81) if logs
                 else np.arange(0.5, min(x.max(), np.quantile(x, 0.995) + 1) + 1.5))
        h, _ = np.histogram(x, edges)
        mid = 0.5 * (edges[1:] + edges[:-1])
        col = np.array([f"#{r:02x}{g:02x}{b:02x}" for r, g, b in _score_colors(x, mid)])
        col[mid < t] = "#dddcd6"
        fig, ax = plt.subplots(figsize=(5.5, 3.4))
        ax.bar(mid, h, width=np.diff(edges), color=col, edgecolor="white", linewidth=0.2)
        ax.axvline(t, color="#0b0b0b", linewidth=1, linestyle="--")
        ax.set(xlabel="log10 pheromone on a point" if logs
               else f"points within radius {self.w_f_rad.value:g}: the smaller of the raw and the diffused count",
               ylabel="points", title=f"kept: {int(keep.sum()):,} of {len(v):,} points (in colour)")
        ax.spines[["top", "right"]].set_visible(False)
        self._fig(self.fig_pre, fig)
        self.filter_info.object = (f"The threshold keeps **{int(keep.sum()):,}** of {len(v):,} points "
                                   f"({keep.mean():.1%}). Grey bars: removed. Coloured bars: kept, with the colours of the view.")
        if preview:
            self._preview = True
            self.refresh_view()

    def _ball_now(self):
        """(radius, label) of the ball for the step that is open: the radius that this step sets."""
        tab, name = self.tabs.active, None
        if tab == 2:
            on_filter = self.pre_tabs.active == self._filter_tab
            name = ({"density": "w_f_rad", "laat": "w_la_rad"}.get(self.w_filt.value) if on_filter
                    else {"saf": "w_saf_h", "mbms": "w_mb_rad"}.get(self.w_diff.value))
        elif tab in (3, 4, 5):
            name = {3: "w_idx_r", 4: "w_gr_r", 5: "w_ag_r"}[tab]
        if name is None:
            return float(self.learner.r), "scale r"
        return float(getattr(self, name).value), RADII[name][1]

    def _on_radius(self, name: str):
        """A radius was moved: if the ball is shown, redraw it. The ball is switched on and off by the user only."""
        if self.X is not None and BALL in self.w_layers.value:
            self.refresh_view()

    def _on_pre_tab(self):
        if self._preview and self.pre_tabs.active != self._filter_tab:
            self._preview = False
            self.refresh_view()
        elif self._scores is not None and self.pre_tabs.active == self._filter_tab and not self._preview:
            self._show_threshold()
        elif BALL in self.w_layers.value:
            self.refresh_view()

    @staticmethod
    def _as_spec(steps):
        return None if not steps else (steps[0][0] if len(steps) == 1 else Pipeline([s for s, _ in steps]))

    @staticmethod
    def _as_code(steps):
        return "None" if not steps else (steps[0][1] if len(steps) == 1 else "Pipeline([" + ", ".join(c for _, c in steps) + "])")

    def _main_steps(self):
        return self._steps((self.w_thin_rad.value, self.w_thin_target.value) if self.w_thin.value else None)

    def _index_steps(self):
        return self._steps((self.w_idx_rad.value, self.w_idx_target.value)) if self.w_idx_thin.value else []

    def _preprocess_spec(self):
        return self._as_spec(self._main_steps())

    def _params(self) -> dict:
        zb = None
        if self.w_zlo.value > 0 or self.w_zhi.value > 0:
            zb = (self.w_zlo.value if self.w_zlo.value > 0 else 0.0, self.w_zhi.value if self.w_zhi.value > 0 else np.inf)
        return dict(
            r=float(self.w_r.value), preprocess=self._preprocess_spec(), smooth_factor=self.w_smooth.value,
            index_radius=float(self.w_idx_r.value), graph_radius=float(self.w_gr_r.value),
            agtm_radius=float(self.w_ag_r.value),
            index_preprocess=self._as_spec(self._index_steps()), index_density_weight=bool(self.w_idx_weight.value),
            graph=self.w_graph.value, dims=sorted(int(j) for j in self.w_dims.value), eta=self.w_eta.value,
            beta=self.w_beta.value, min_nodes=self.w_minnodes.value or None, drop_empty_graphs=self.w_drop_empty.value,
            n_runs=int(self.w_runs.value or 1), bridge=float(self.w_bridge.value or 0.0), epsilon=self.w_eps.value,
            background=self.w_bg.value,
            agtm_params=dict(max_iter=self.w_iter.value, on_degenerate=self.w_degen.value, zeta_bounds=zb))

    def _sync_params(self):
        """Push widget values to the learner; only real changes mark stages stale."""
        L = self.learner
        for k, v in self._params().items():
            if repr(getattr(L, k)) != repr(v):
                L.set_params(**{k: v})

    def _run_step(self, step: int):
        self._guard(self._run_step_impl, step)

    def _run_step_impl(self, step: int):
        if self.learner is None:
            raise ValueError("load a data set and apply the features first")
        if step == 4 and not self.w_dims.value:
            raise ValueError("select at least one dimension to extract")
        if self.w_beta.value >= self.w_eta.value:
            raise ValueError("the merge tolerance beta must be smaller than the step size eta")
        if step == 2 and self.w_filt.value != "none" and self._scores is None:
            self._filter_scores()                      # the scores fix the threshold that is applied and are shown below
        self._sync_params()
        L = self.learner
        self._preview = False
        self._say(f"Running {STEPS[step].lower()}…", "info")
        L.run(until=STAGE_OF_STEP[step])
        t = L.timings_.get(STAGE_OF_STEP[step], 0.0)
        if step == 2:
            n = len(L.preprocess_)
            self._say(f"Preprocessing kept **{n:,}** of {len(self.X):,} points ({n / len(self.X):.1%}) in {t:.1f} s.",
                      "success")
            self.w_layers.value = ["Raw data", "Diffused points"]
        elif step == 3:
            c = L.dim_result_.counts_per_dim()
            self._say("Dimensionality index: " + ", ".join(
                f"**{v:,}** points {k}-D" if k else f"{v:,} undetermined" for k, v in sorted(c.items()))
                + f" ({t:.1f} s).", "success")
            self.w_layers.value = ["Dimensionality index"]
        elif step == 4:
            n = sum(len(v) for v in L.graphs_.values())
            self._say(f"Found **{n}** manifold graph{'s' if n != 1 else ''}: " + ", ".join(
                f"{len(v)} of dimension {k}" for k, v in L.graphs_.items()) + f" ({t:.1f} s)."
                + (f" **{L.n_empty_graphs_}** of them {'have' if L.n_empty_graphs_ != 1 else 'has'} no attached points "
                   "(points 0 in the table); tick *Discard graphs without attached points* to remove them."
                   if L.n_empty_graphs_ and not L.drop_empty_graphs else ""),
                "success" if n else "warning")
            self.w_layers.value = ["Kept points (noisy)", "Graphs"]
        elif step == 5:
            n = len([m for m in L.manifolds_ if m.agtm is not None])
            self._say(f"Fitted **{n}** density model{'s' if n != 1 else ''} in {t:.1f} s.", "success" if n else "warning")
            self.w_layers.value = ["Attached points", "AGTM (fitted graph)"]
            self.w_manifold.options = {"All": -1, **{f"{k}: {m.dim}-D, {m.graph.n_nodes} nodes, {m.n_points:,} points": k
                                                     for k, m in enumerate(L.manifolds_)}}
            self.w_manifold.value = -1
        self._diagnostics(step)
        self.refresh_view()
        self._update_status()

    def _fig(self, pane, fig):
        import matplotlib.pyplot as plt

        pane.object = fig
        plt.close(fig)

    def _diagnostics(self, step: int):
        import pandas as pd

        L = self.learner
        if step == 2:
            n = len(L.preprocess_)
            if self._scores is not None:
                self._show_threshold(preview=False)
            self.filter_info.object = (f"Applied: **{n:,}** of {len(self.X):,} points were kept."
                                       if self.w_filt.value != "none" else "No filter: every point was kept.")
        elif step == 3:
            c = L.dim_result_.counts_per_dim()
            self.dim_info.object = " | ".join(f"**{k}-D**: {v:,}" if k else f"undetermined: {v:,}" for k, v in sorted(c.items()))
            self._fig(self.fig_dim, viz.plot_simplex(L.dim_result_, figsize=(7, 3.4)))
        elif step == 4:
            rows = [dict(dim=j, nodes=g.n_nodes, edges=g.n_edges, points=len(g.points), length=round(g.total_length(), 3))
                    for j, gs in L.graphs_.items() for g in gs]
            self.graph_table.object = pd.DataFrame(rows) if rows else pd.DataFrame({"result": ["no graphs found"]})
            self.loss_info.object = self._loss_text()
        elif step == 5:
            fitted = [m for m in L.manifolds_ if m.agtm is not None]
            if fitted:
                self._fig(self.fig_agtm, viz.plot_loglik(L, figsize=(6, 3.4)))
            lines = []
            for k, m in enumerate(L.manifolds_):
                if m.agtm is None:
                    continue
                dg = m.agtm.diagnostics_
                lines.append(f"- manifold {k}: {m.agtm.n_iter_} iterations, {dg['status']}, "
                             f"{len(dg['degenerate'])} of {m.graph.n_nodes} components degenerate")
            self.agtm_info.object = "\n".join(lines)

    def _on_tab(self):
        if self.tabs.active == 6:
            self._explore()
        elif self.X is not None and (BALL in self.w_layers.value or self._preview):
            self.refresh_view()                            # the ball takes the radius of the step; the preview belongs to step 3

    def _export_notes(self):
        """What the membership file will be, and a warning when the downloads are large."""
        from manydream.results import membership_layout

        L = self.learner
        if L is None or L._done < 4 or not L.manifolds_:
            self.member_note.object, self.large_note.visible = "", False
            return
        n, K = len(self.X), len([m for m in L.manifolds_ if m.agtm is not None])
        top = int(min(self.w_member_top.value or 3, K))
        size = {"wide": n * (26 + 2.6 * K), "compact": n * (40.0 + 12.0 * top)}   # bytes, from the files written in the tests
        lay = membership_layout(K, self.w_member.value)
        self.w_member_top.disabled = lay != "compact"
        show = lambda b: f"{b / 1e9:.1f} GB" if b >= 1e9 else f"{max(b / 1e6, 0.1):.0f} MB"   # noqa: E731
        self.member_note.object = (f"{n:,} points, {K:,} structures: the file will be "
                                   f"{'the full table' if lay == 'wide' else 'compact'}, about {show(size[lay])}"
                                   + (f" (the full table would be about {show(size['wide'])}). It keeps the {top} most "
                                      "probable structures of every point; its column `p_other` is the probability on "
                                      "all the others, so 0 there means nothing was lost." if lay == "compact" else "."))
        big = size[lay] > 200e6 or n > 200_000
        self.large_note.object = ("This is a large data set. A download is built on the machine that runs the GUI and then "
                                  "passes through the browser, which holds it in memory once more. Prefer **Save the ticked "
                                  "items to the folder** at the bottom of this step: the files are written to the disk directly.")
        self.large_note.visible = bool(big)

    def _explore(self):
        L = self.learner
        self._export_notes()
        if L is None or L._done < 4 or not L.manifolds_:
            self.fig_explore.object = None
            return
        k = self.w_manifold.value
        self.refresh_view()
        is_curve = k is not None and k >= 0 and L.manifolds_[k].dim == 1 and L.manifolds_[k].agtm is not None
        if self.sv_box.visible != is_curve or getattr(self, "_sv_for", None) != k:
            self.sv_box.visible, self._sv_for, self._sv_frames = is_curve, k, None
            self.fig_sv_prof.object = self.fig_sv_frame.object = None
            self.w_sv_frame.visible = self.dl_sv_movie.visible = False
            self.sv_figures.visible = is_curve
            self.sv_info.object = ""
            if is_curve:
                passive = [c for c in self.columns if c not in self.feature_names]
                self._sv_silent = True                     # set the defaults without drawing three times
                self.w_sv_vals.options = self.w_sv_fvals.options = list(self.columns)
                self.w_sv_vals.value = self.w_sv_fvals.value = (passive or list(self.feature_names))[:2]
                self.w_sv_rmax.value, self.w_sv_side.value = float(L.r), 2.0 * float(L.r)
                self._sv_silent = False
                self._sv_auto("both")
        if k is None or k < 0:
            self.w_quantity.disabled = True
            self.md_explore.object = "*All structures: convergence of the fits. Select one structure to see a quantity on it.*"
            self._fig(self.fig_explore, viz.plot_loglik(L, figsize=(6, 3.4)))
            return
        self.w_quantity.disabled = False
        m = L.manifolds_[k]
        if m.agtm is None:
            self.fig_explore.object = None
            return
        q = self.w_quantity.value
        vals = None if q == "curvature" else self.table[:, self.columns.index(q)]
        self.md_explore.object = (f"*{q} along the filament*" if m.dim == 1 else f"*{q} on the unfolded graph*")
        if m.dim == 1:
            fig = viz.plot_profile(m, self.X if vals is not None else None, vals, label=q, figsize=(6, 3.2))
        elif vals is None:
            fig = viz.plot_unfolded(m, m.agtm.edge_curvature(), label="curvature", figsize=(5.5, 4.6))
        else:
            fig = viz.plot_unfolded(m, node_values=m.agtm.node_means(self.X, vals), label=q, figsize=(5.5, 4.6))
        self._fig(self.fig_explore, fig)

    # ------------------------------------------------------------------ views of a filament
    def _sv_target(self, view: str = "profile"):
        L = self._need_fit()
        k = self.w_manifold.value
        if k is None or k < 0 or L.manifolds_[k].dim != 1 or L.manifolds_[k].agtm is None:
            raise ValueError("select a fitted 1-D manifold first")
        chosen = self.w_sv_vals.value if view == "profile" else self.w_sv_fvals.value
        if not chosen:
            raise ValueError(f"choose at least one quantity for the {'profile' if view == 'profile' else 'frames'}")
        return L.manifolds_[k], {c: self.table[:, self.columns.index(c)] for c in chosen}

    def _sv_auto(self, which: str):
        """Draw the views of the selected filament without waiting for the buttons."""
        L, k = self.learner, self.w_manifold.value
        if (self._sv_silent or not self.w_sv_auto.value or L is None or L._done < 4 or k is None or k < 0
                or L.manifolds_[k].dim != 1 or L.manifolds_[k].agtm is None):
            return
        if which in ("both", "profile") and self.w_sv_vals.value:
            self._sv_profile()
        if which in ("both", "frames") and self.w_sv_fvals.value:
            self._sv_compute_frames()
        if which == "both":
            self._say("Both views of the filament are drawn above the 3-D view, each under its settings; move the slider "
                      "to walk along it.", "success")

    def _sv_profile(self):
        from manydream import streamviz as sv

        m, vals = self._sv_target()
        res = sv.bidimensional_profile(m, self.X, vals, r_max=float(self.w_sv_rmax.value), n_radial=int(self.w_sv_nrad.value))
        self._fig(self.fig_sv_prof, sv.plot_bidimensional_profile(res, figsize=(11, 1.6 * (len(vals) + 1) + 0.7)))
        self.sv_figures.visible = True
        self._say("Bi-dimensional profile: position along the filament against distance from its core.", "success")

    def _sv_compute_frames(self):
        from manydream import streamviz as sv

        m, vals = self._sv_target("frames")
        self._sv_frames = sv.comoving_frames(m, self.X, vals, side=float(self.w_sv_side.value), upsample=int(self.w_sv_up.value),
                                             half_thickness=float(self.w_sv_thick.value) or None)
        n = len(self._sv_frames["centers"])
        self.w_sv_frame.param.update(start=0, end=n - 1, value=n // 2, visible=True)
        self.dl_sv_movie.visible = self.sv_figures.visible = True
        pts = self._sv_frames["n_points"]
        self.sv_info.object = (f"{n} frames; points on a plane: median {int(np.median(pts))}, fewest {int(pts.min())}."
                               + (" Few points per plane: increase the half thickness." if np.median(pts) < 20 else ""))
        self._sv_show_frame()
        self._say(f"Computed {n} co-moving frames; move the slider to walk along the filament.", "success")

    def _sv_show_frame(self):
        from manydream import streamviz as sv

        if self._sv_frames is None:
            return
        self._fig(self.fig_sv_frame, sv.plot_comoving_frame(self._sv_frames, int(self.w_sv_frame.value), self.X))

    def _dl_frames_movie(self):
        from manydream import streamviz as sv

        if self._sv_frames is None:
            raise ValueError("compute the co-moving frames first")
        with tempfile.TemporaryDirectory() as tmp:
            out = sv.animate_comoving_frames(self._sv_frames, Path(tmp) / "frames.mp4", self.X)
            self.dl_sv_movie.filename = "comoving_frames" + out.suffix
            return io.BytesIO(out.read_bytes())

    # ------------------------------------------------------------------ 3-D view
    def _view(self):
        feats = self.feature_names
        if self.w_pca.value and len(feats) > 2:
            return viz.View(self.X, projection="pca", names=feats)
        axes = [feats.index(w.value) for w in self.w_ax if w.value in feats]
        axes = list(dict.fromkeys(axes))
        if len(axes) < 2:
            axes = list(range(min(3, len(feats))))
        return viz.View(self.X, axes=axes, names=feats)

    def _ball_place(self, sc):
        """Where the ball is drawn: at the centre of the view, the point the camera turns around, taken when
        the layer is ticked and kept from then on. Changing the radius then resizes the ball in place, turning
        the view leaves it where it is on the screen, and zooming enlarges it with the data, since it is an
        object of that radius among the points."""
        at = self._ball_at.get(self._frame)
        if at is None:
            lo, hi = sc.extent()
            pad = 0.02 * np.maximum(hi - lo, 1e-12)
            lo, hi = lo - pad, hi + pad
            at = 0.5 * (lo + hi)
            cam = (self._cams.get(self._frame) or {}).get("center") if self.w_keep_view.value else None
            if cam and sc.bounds is not None:
                # plotly's scene coordinates: the box of the axes, scaled so that its sides have geometric mean 1
                span = np.maximum(hi - lo, 1e-12)
                live = span > 1e-9 * span.max()
                g = float(np.exp(np.log(span[live]).mean())) / self._zooms.get(self._frame, 1.0)
                at = np.clip(at + g * np.array([cam.get(k, 0.0) for k in "xyz"], float), lo, hi)
            if sc.flat:
                at[2] = 0.0
            self._ball_at[self._frame] = at
        return at

    def _on_camera(self, event):
        """Remember the view the user set by rotating, zooming or panning the 3-D view."""
        new, frame = event.new or {}, getattr(self, "_frame", None)
        if frame is None:
            return
        if new.get("scene.camera"):
            self._cams[frame] = new["scene.camera"]
        ar, base = new.get("scene.aspectratio"), self._base_ar.get(frame)
        if ar and base is not None and base[0] > 0:        # a parallel view is zoomed by enlarging the box
            self._zooms[frame] = float(np.clip(ar["x"] / base[0], 1e-3, 1e3))

    def _reset_view(self):
        self._cams.clear()
        self._zooms.clear()
        self._ball_at.clear()
        self.refresh_view()

    def refresh_view(self):
        if self.X is None:
            return
        L, v = self.learner, self._view()
        on = set(self.w_layers.value)
        sc = Scene(labels=tuple(v.labels), flat=v.ndim == 2)
        rng = np.random.default_rng(0)
        # the view the user left is kept through every change: the axes keep the extent of the whole data set,
        # and the camera is the one they last set for these axes
        V = to_xyz(v(self.X))
        sc.bounds = (V.min(0), V.max(0))
        self._frame = (tuple(v.labels), sc.flat)
        if self.w_keep_view.value:
            sc.camera = self._cams.get(self._frame)

        def sub(n):
            return np.sort(rng.choice(n, self.max_display, replace=False)) if n > self.max_display else np.arange(n)

        focus = self.w_manifold.value if (L is not None and L._done >= 4 and self.w_manifold.value is not None) else -1
        if focus >= 0 and self.tabs.active == 6:           # one structure isolated: the axes close in on it
            sc.bounds, self._frame = None, self._frame + ("one structure",)
            sc.camera = self._cams.get(self._frame) if self.w_keep_view.value else None
        preview = self._preview and self._scores is not None and self.tabs.active == 2
        if preview:                                   # only the points that the threshold keeps, coloured by their score
            scv = self._scores
            _, keep = self._threshold()
            x = np.log10(np.maximum(scv["values"], 1e-300)) if scv["kind"] == "laat" else scv["values"]
            k = np.flatnonzero(keep)
            k = k[sub(len(k))]
            sc.points("kept by the threshold", v(scv["points"][k]), _score_colors(x)[k] if len(k) else "#2a78d6", 1.8, 0.9)
        if "Raw data" in on and not preview:
            s = sub(len(self.X))
            col = "#b9b8b2"
            if self.w_colour.value != "(none)":
                col = _colormap(self.table[:, self.columns.index(self.w_colour.value)])[s]
            sc.points("raw data", v(self.X[s]), col, 1.5, 0.6)
        if L is not None and L._done >= 1 and not preview:
            pre = L.preprocess_
            s = sub(len(pre))
            if "Kept points (noisy)" in on:
                sc.points("kept points", v(pre.noisy[s]), "#8fb5e6", 1.5, 0.7)
            if "Diffused points" in on:
                sc.points("diffused points", v(pre.diffused[s]), "#eb6834", 1.8, 0.9)
            if "Dimensionality index" in on and L._done >= 2:
                idx = L.dim_result_.index[s]
                for j in np.unique(idx):
                    sc.points("undetermined" if j == 0 else f"{j}-D", v(pre.diffused[s][idx == j]),
                              viz.DIM_COLORS.get(int(j), "#0b0b0b"), 1.8)
        if L is not None and L._done >= 3 and not preview:
            fitted = L._done >= 4
            items = list(enumerate(L.manifolds_)) if fitted else list(enumerate(g for gs in L.graphs_.values() for g in gs))
            for k, it in items:
                if focus >= 0 and k != focus:
                    continue
                g = it.graph if fitted else it
                c = viz.color_of(k)
                if "Attached points" in on:
                    pts = L.X_[it.point_indices] if fitted else L.preprocess_.noisy[g.points]
                    sc.points(f"points of {k}", v(pts[sub(len(pts))]), c, 1.6, 0.55)
                if "Graphs" in on:
                    sc.lines(f"graph {k}", v(g.nodes), g.edges, c, 2.5)
                if "AGTM (fitted graph)" in on and fitted and it.agtm is not None:
                    sc.lines(f"AGTM {k}", v(it.agtm.means_), g.edges, c if "Graphs" not in on else "#0b0b0b", 2.5)
        if LOST in on and L is not None and L._done >= 3 and not preview:
            from manydream.results import STATUS, point_status

            st = point_status(L)
            s = sub(len(self.X))
            for k in (1, 2, 3, 5, 4, 0):                  # the discarded pieces are drawn late, on top
                m = st[s] == k
                if m.any():
                    sc.points(STATUS[k], v(self.X[s][m]), STATUS_COLORS[k], 1.5 if k in (0, 1) else 2.4, 0.35 if k in (0, 1) else 0.95)
        if BALL in on and L is not None:
            rad, what = self._ball_now()
            sc.sphere(f"{what} = {rad:g}", self._ball_place(sc), rad)
        else:
            self._ball_at.pop(self._frame, None)          # ticked again later: placed at the centre of the view then
        if not sc.layers:
            sc.points("raw data", v(self.X[sub(len(self.X))]), "#b9b8b2", 1.5, 0.3)
        sc.perspective = bool(self.w_perspective.value)
        if self.w_keep_view.value:
            sc.zoom = self._zooms.get(self._frame, 1.0)
        base = sc.proportions()
        if base is not None:
            self._base_ar[self._frame] = base
        pane, used = render(sc, self.backend, pane=getattr(self, "_pane", None),
                            camera=(self.w_az.value, self.w_el.value, self.w_zoom.value))
        if pane is not getattr(self, "_pane", None):
            self._pane = pane
            if "relayout_data" in pane.param:              # before the pane goes on the page, or the script is not sent
                pane.param.watch(self._on_camera, "relayout_data")
                pane.jscallback(relayout_data=WHEEL_CAMERA_JS)
            self.view_holder[:] = [pane]
        shown = min(len(self.X), self.max_display)
        self.backend_note.object = (
            f"3-D renderer: {used}" + (" (drag to rotate, scroll to zoom)" if used == "plotly" else
                                       " (server-rendered image; use the sliders to move the camera)")
            + (f" \u00b7 showing {shown:,} of {len(self.X):,} points per layer" if len(self.X) > shown else ""))

    # ------------------------------------------------------------------ export
    def _need_fit(self):
        if self.learner is None or self.learner._done < 4:
            raise ValueError("run all steps first")
        return self.learner

    def _write(self, key: str, path: Path) -> Path:
        """Write one export to ``path`` (a file) and return the file written. Everything goes to the disk directly."""
        import matplotlib.pyplot as plt

        from manydream import results

        L, path = self._need_fit() if key != "script" else self.learner, Path(path)
        if key == "script":
            if L is None:
                raise ValueError("load a data set first")
            path.write_text(self.script(), encoding="utf-8")
        elif key == "model":
            with open(path, "wb") as fh:
                pickle.dump(L, fh, protocol=pickle.HIGHEST_PROTOCOL)
        elif key == "labels":
            kept = np.zeros(len(self.X), int)
            kept[L.preprocess_.indices] = 1
            head = ",".join(["row", "kept", "dim_index", "manifold"] + self.feature_names + ["status"])
            status = results.point_status(L)
            feats = self.table[:, [self.columns.index(f) for f in self.feature_names]]
            with open(path, "w", encoding="utf-8") as fh:
                fh.write(head + "\n")
                for a in range(0, len(self.X), 200_000):          # in blocks: no second copy of the table
                    z = slice(a, a + 200_000)
                    np.savetxt(fh, np.column_stack([np.arange(len(self.X))[z], kept[z], L.dim_index_[z], L.labels_[z], feats[z], status[z]]),
                               delimiter=",", fmt=["%d"] * 4 + ["%.10g"] * len(self.feature_names) + ["%d"])
        elif key == "diffused":
            results.save_diffused(L, path, names=self.feature_names, scaling=self.scaling)
        elif key == "membership":
            path = Path(results.save_membership(L, path, layout=self.w_member.value,
                                                top=int(self.w_member_top.value or 3)))
        elif key == "skeleton":
            import zipfile

            with tempfile.TemporaryDirectory() as tmp, zipfile.ZipFile(path, "w", zipfile.ZIP_DEFLATED) as z:
                for f in results.save_skeleton(L, Path(tmp) / "skeleton"):
                    z.write(f, f.name)
        elif key == "summary":
            v = self._view()
            fig = viz.plot_summary(L, names=self.feature_names, **(dict(projection="pca") if v.basis is not None else dict(axes=v.axes)))
            fig.savefig(path, format="png", dpi=150)
            plt.close(fig)
        elif key == "viewer":
            self._write_viewer(path)
        else:
            raise KeyError(key)
        return path

    def _write_viewer(self, path: Path):
        """Standalone HTML viewer of the session: one global model built on the graphs that were found."""
        from manydream.hierarchy import HierarchicalAGTM
        from manydream.viewer import export_viewer

        L = self._need_fit()
        graphs = [g for gs in L.graphs_.values() for g in gs]
        if not graphs:
            raise ValueError("no graphs were found; nothing to show")
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            H = HierarchicalAGTM(background=max(float(self.w_bg.value), 0.01),
                                 agtm_params=self._params()["agtm_params"]).set_data(self.X)
            H.add_children(graphs)
        H.detections_ = [{"level": 2, "parent": "root", "r": float(L.r), "learner": L, "region": np.arange(len(self.X))}]
        extra = {c: self.table[:, k] for k, c in enumerate(self.columns) if c not in self.feature_names}
        export_viewer(path, self.X, {"GUI session": H}, names=self.feature_names, title="MANY-DREAM viewer", extra=extra,
                      max_points=int(self.w_viewer_max.value or 0) or None)

    def _download(self, key: str):
        """One export for a download button: built in a temporary file, then handed to the browser."""
        with tempfile.TemporaryDirectory() as tmp:
            return io.BytesIO(self._write(key, Path(tmp) / self.exports[key][0]).read_bytes())

    def _dl_model(self):
        return self._download("model")

    def _dl_labels(self):
        return self._download("labels")

    def _loss_text(self) -> str:
        """Where the points ended after the graphs step, as counts."""
        from manydream.results import STATUS, point_status

        L = self.learner
        st = np.bincount(point_status(L), minlength=len(STATUS))
        n = max(int(st.sum()), 1)
        what = {2: "enlarge the radius of the index (step 4)",
                3: "their index is " + ", ".join(f"{j}-D ({c:,})" for j, c in sorted(L.dim_result_.counts_per_dim().items())
                                                if j > 0 and j not in L.graphs_)
                   + ": a structure about as thick as the radius looks like a volume to the index; enlarge the radius "
                     "of the index or diffuse more (step 3), or tick that dimension above",
                4: "lower *Minimum nodes per graph* or raise the bridging",
                5: "crawling could not start or continue there: enlarge the radius of the graphs"}
        lines = [f"- {STATUS[k]}: **{st[k]:,}** ({100 * st[k] / n:.1f} %)" + (f" — {what[k]}" if k in what else "")
                 for k in range(len(STATUS)) if st[k]]
        return "**Where the points ended** (tick the layer *" + LOST + "* to see them in the view):\n" + "\n".join(lines)

    def _dl_diffused(self):
        return self._download("diffused")

    def _dl_viewer(self):
        return self._download("viewer")

    def _dl_skeleton(self):
        return self._download("skeleton")

    def _dl_membership(self):
        return self._download("membership")

    def _dl_summary(self):
        return self._download("summary")

    def _save_to_folder(self):
        """Write the ticked exports into the chosen folder of this machine, one after the other."""
        if not self.w_out_what.value:
            raise ValueError("tick at least one item to save")
        if "script" not in self.w_out_what.value or len(self.w_out_what.value) > 1:
            self._need_fit()
        folder = Path(self.w_out.value.strip() or ".").expanduser()
        folder.mkdir(parents=True, exist_ok=True)
        done = []
        for key in self.exports:
            if key not in self.w_out_what.value:
                continue
            self._say(f"Saving: {self.exports[key][1]}…", "info")
            t0 = time.time()
            f = self._write(key, folder / self.exports[key][0])
            done.append(f"- `{f.name}` ({_size(f)}, {time.time() - t0:.1f} s): {self.exports[key][2]}")
            if key == "membership":
                done[-1] += self._member_check(f)
            self.save_info.object = f"Saved in `{folder.resolve()}`:\n" + "\n".join(done)
        self._say(f"Saved {len(done)} file{'s' if len(done) != 1 else ''} in {folder.resolve()}", "success")

    def _member_check(self, f) -> str:
        """For a compact membership file: whether the structures kept per point were enough."""
        from manydream.results import check_compact_membership

        try:
            c = check_compact_membership(f)
        except ValueError:                                # the full table: nothing is left out
            return ""
        if c["points_above"] == 0:
            return (f" **Check:** with {c['top']} structures per point nothing was lost (largest `p_other` "
                    f"{c['max_p_other']:.1g}).")
        return (f" **Check:** {c['points_above']:,} of {c['points']:,} points have more than 0.001 of their probability on "
                f"structures that were not written (largest `p_other` {c['max_p_other']:.2g}). Raise *Compact: structures "
                "kept per point* and save again.")

    def script(self) -> str:
        """Python script reproducing the current session."""
        p = self._params()
        feats = self.feature_names
        pre, idx = self._as_code(self._main_steps()), self._as_code(self._index_steps())
        if self.source in EXAMPLES:
            fn = {"Three interlocked toroids (3-D)": "make_three_toroids(scale=0.6, random_state=0)",
                  "Mixed manifolds D1 (3-D)": "make_d1(random_state=0)",
                  "Three filaments (3-D)": "make_filaments(random_state=0)",
                  "3-torus (4-D)": "make_torus3(random_state=0)",
                  "Filament network, sparse ends (3-D)": "make_filament_network(random_state=0)"}[self.source]
            load = f"table = manydream.datasets.{fn}.X\ncolumns = {self.columns!r}"
        else:
            load = f"table, columns = manydream.io.load_table({self.source!r})  # adjust the path"
        lines = [
            "# Generated by manydream-gui: reproduces the session.", "import numpy as np", "import manydream",
            "from manydream.preprocess import LAAT, MBMS, SAF, DensityFilter, DensityThin, Pipeline", "", load,
            f"features = {feats!r}", "X = table[:, [columns.index(f) for f in features]]",
        ]
        if self.w_standardise.value:
            lines.append("X = (X - X.mean(0)) / X.std(0)")
        lines += [
            "", f"preprocess = {pre}", f"index_preprocess = {idx}      # where the dimensionality index is estimated", "",
            "learner = manydream.MultiManifoldLearner(",
            f"    r={p['r']!r}, preprocess=preprocess, index_radius={p['index_radius']!r}, smooth_factor={p['smooth_factor']!r},",
            f"    graph_radius={p['graph_radius']!r}, agtm_radius={p['agtm_radius']!r},",
            f"    index_preprocess=index_preprocess, index_density_weight={p['index_density_weight']!r},",
            f"    graph={p['graph']!r}, dims={p['dims']!r}, eta={p['eta']!r}, beta={p['beta']!r}, "
            f"min_nodes={p['min_nodes']!r}, drop_empty_graphs={p['drop_empty_graphs']!r}, n_runs={p['n_runs']!r}, bridge={p['bridge']!r},",
            f"    epsilon={p['epsilon']!r}, background={p['background']!r},",
            f"    agtm_params={p['agtm_params']!r},".replace("inf", "np.inf"),
            "    random_state=0,", ").fit(X)", "", "print(learner.summary())",
            "# learner.manifolds_, learner.dim_index_, learner.labels_, learner.score_samples(X) ...",
            "# import manydream.viz as viz; viz.plot_summary(learner).savefig('summary.png', dpi=150)", "",
        ]
        return "\n".join(lines)

    def _dl_script(self):
        return self._download("script")


def create_app(path: str | None = None, backend: str = "plotly", max_display: int = 40000):
    """Build the GUI and return the Panel object (servable; also usable inside a notebook)."""
    import panel as pn

    pn.extension("plotly", notifications=False)
    return App(path, backend, max_display).layout()


def main(argv=None):
    parser = argparse.ArgumentParser(prog="manydream-gui", description="Step-by-step GUI for MANY-DREAM (opens in the browser).")
    parser.add_argument("file", nargs="?", help="table to load at start (csv, txt, npy, npz, h5, fits)")
    parser.add_argument("--port", type=int, default=5006)
    parser.add_argument("--address", default="localhost", help="address to listen on (default: localhost only)")
    parser.add_argument("--backend", choices=["plotly", "pyvista"], default="plotly",
                        help="3-D view: plotly = interactive WebGL in the browser (default); pyvista = "
                             "server-rendered images with camera sliders (needs off-screen OpenGL)")
    parser.add_argument("--max-display", type=int, default=40000, help="points drawn per layer")
    parser.add_argument("--no-browser", action="store_true", help="do not open a browser window")
    args = parser.parse_args(argv)
    try:
        import panel as pn
    except ImportError as exc:  # pragma: no cover
        raise SystemExit("The GUI needs extra packages: pip install 'manydream[gui]'") from exc
    if args.backend == "pyvista" and not pyvista_available():
        raise SystemExit("PyVista cannot render off-screen on this machine; install an OpenGL library "
                         "(e.g. sudo apt install libosmesa6) or use the default --backend plotly")
    pn.extension("plotly")
    print(f"manydream-gui: http://{args.address}:{args.port}  (Ctrl+C to stop)")
    pn.serve(lambda: create_app(args.file, args.backend, args.max_display), port=args.port, address=args.address,
             show=not args.no_browser, title="MANY-DREAM", websocket_origin="*" if args.address != "localhost" else None,
             threaded=False)


if __name__ == "__main__":
    main()
