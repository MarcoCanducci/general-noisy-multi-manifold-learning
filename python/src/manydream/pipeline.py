"""One-call estimator chaining preprocessing, dimensionality index, graph extraction and AGTM."""
from __future__ import annotations

import time
import warnings
from dataclasses import dataclass, field

import numpy as np

from ._util import as_points, check_radius, rng_from, set_num_threads
from .agtm import AGTM, DegenerateModelWarning, MultiManifoldModel
from .crawling import ManifoldGraph, multi_manifold_crawl
from .dimension import DimIndexResult, dimensionality_index
from .epsgraph import epsilon_graph
from .preprocess import PreprocessResult, resolve

__all__ = ["MultiManifoldLearner", "Manifold", "STAGES"]

STAGES = ("preprocess", "dimension", "graphs", "agtm")

# which stage each parameter first affects
_PARAM_STAGE = {
    "r": 0, "preprocess": 0,
    "smooth_factor": 1, "index_radius": 1, "dim_min_points": 1, "index_preprocess": 1, "index_density_weight": 1,
    "dims": 2, "graph": 2, "graph_radius": 2, "agtm_radius": 3, "eta": 2, "beta": 2, "min_points": 2, "min_nodes": 2, "min_residual": 2, "n_runs": 2, "bridge": 2, "drop_empty_graphs": 2,
    "angle_threshold": 2, "attach": 2,
    "epsilon": 3, "agtm_params": 3, "background": 3,
    "random_state": 2, "n_jobs": 0, "verbose": 4,
}


@dataclass(eq=False)
class Manifold:
    """One detected manifold.

    Attributes
    ----------
    dim : intrinsic dimension
    graph : ManifoldGraph skeleton (``graph.nodes`` are the crawled positions)
    agtm : fitted AGTM density model (None if fitting was skipped)
    point_indices : rows of the original data attached to this manifold
    """

    dim: int
    graph: ManifoldGraph
    agtm: AGTM | None
    point_indices: np.ndarray
    warnings: list = field(default_factory=list)

    @property
    def n_points(self) -> int:
        return len(self.point_indices)

    def __repr__(self) -> str:
        ll = "" if self.agtm is None else f", loglik={self.agtm.loglik_[-1]:.3g}"
        return (f"Manifold(dim={self.dim}, nodes={self.graph.n_nodes}, edges={self.graph.n_edges}, "
                f"points={self.n_points}{ll})")


class MultiManifoldLearner:
    """Detect and model noisy manifolds of different dimensions in a point cloud.

    Parameters
    ----------
    r : float
        Characteristic scale: radius of the local neighbourhoods used by the dimensionality
        index and by crawling. It is the physical size at which a structure is locally linear,
        i.e. can be approximated by a flat patch of its own dimension; larger than the noise
        across the structures. The single most important parameter.
    preprocess : str, Preprocessor, list or None
        Denoising / diffusion stage. ``"saf"`` (default) runs SAF diffusion followed by the
        density filter; ``None`` uses the data as they are; any object implementing
        :class:`manydream.preprocess.Preprocessor` (or a list of them) can be given.
    dims : iterable of int, optional
        Intrinsic dimensions to extract. Default ``1 .. d-1``.
    graph : {"crawl", "epsilon"}
        Manifold crawling (accurate, default) or the faster epsilon-graph alternative.
    eta, beta : float
        Crawling step size and merge tolerance, in units of the radius of the graphs.
    graph_radius : float, optional
        Radius used to build the graphs (crawling or epsilon-graph). Default: the radius of the
        dimensionality index (``index_radius``, or ``r``).
    agtm_radius : float, optional
        Points closer than this to a node of a graph are attached to it and used to fit its
        density model. Default: the radius of the dimensionality index.
    epsilon : int
        Spacing in hops of the AGTM basis-function centres.
    smooth_factor : float
        Spatial smoothing radius of the dimensionality index, in units of the radius of its
        neighbourhoods.
    index_radius : float, optional
        Radius of the neighbourhoods on which the dimensionality index is estimated. Default ``r``.
    index_preprocess : preprocessing step, pipeline or name, optional
        If given, the dimensionality index is estimated on the points this preprocessing leaves
        (typically ``Pipeline([DensityThin(...), SAF(), DensityFilter()])``) and carried to every
        modelled point from its nearest neighbour among them. Use it when the density varies so
        much that the smoothed index of the dense core spreads over everything else, while all
        points should still be used to build the graphs. Details are kept in ``index_source_``.
    attach : {"same_dim", "all"}
        Noisy points used to train each AGTM: those within ``r`` of the graph nodes whose
        dimensionality index equals the manifold's dimension, or all of them.
    background : float
        Weight of a uniform background component in the combined model (0 = none).
    agtm_params : dict, optional
        Extra keyword arguments for :class:`manydream.AGTM`.
    random_state : int or Generator, optional
    n_jobs : int, optional
        Threads for the compiled kernels (default: all cores).
    verbose : bool

    Attributes (after ``fit``)
    --------------------------
    preprocess_ : PreprocessResult
    dim_result_ : DimIndexResult (for the preprocessed points)
    dim_index_ : (n_samples,) dimensionality index of every input point (0 = removed/undetermined)
    graphs_ : dict dim -> list of ManifoldGraph
    manifolds_ : list of Manifold
    model_ : MultiManifoldModel (None if no manifold was found)
    labels_ : (n_samples,) index of the manifold each input point is attached to (-1 = none).
        Manifolds are numbered by dimension, then by decreasing number of attached points. A point
        within ``agtm_radius`` of the nodes of several graphs gets the one whose model, weighted by
        its share of the points, gives it the highest density; a point the filter removed, or
        farther than that radius from every graph, gets -1.
    timings_ : dict stage -> seconds
    """

    def __init__(self, r: float, *, preprocess="saf", dims=None, graph: str = "crawl", eta: float = 0.75,
                 beta: float = 0.4, epsilon: int = 1, smooth_factor: float = 1.0, index_radius: float | None = None,
                 graph_radius: float | None = None, agtm_radius: float | None = None,
                 dim_min_points: int | None = None, index_preprocess=None, index_density_weight: bool = False,
                 min_points: int = 5, min_nodes: int | None = None,
                 min_residual: int = 20, n_runs: int = 1, bridge: float = 0.0, drop_empty_graphs: bool = False, angle_threshold: float = 2.0 / 3.0,
                 attach: str = "same_dim",
                 background: float = 0.0, agtm_params: dict | None = None, random_state=None,
                 n_jobs: int | None = None, verbose: bool = False):
        self.r = r
        self.preprocess = preprocess
        self.dims = dims
        self.graph = graph
        self.eta = eta
        self.beta = beta
        self.epsilon = epsilon
        self.smooth_factor = smooth_factor
        self.index_radius = index_radius
        self.graph_radius = graph_radius
        self.agtm_radius = agtm_radius
        self.dim_min_points = dim_min_points
        self.index_preprocess = index_preprocess
        self.index_density_weight = index_density_weight
        self.min_points = min_points
        self.min_nodes = min_nodes
        self.drop_empty_graphs = bool(drop_empty_graphs)
        self.min_residual = min_residual
        self.n_runs = n_runs
        self.bridge = bridge
        self.angle_threshold = angle_threshold
        self.attach = attach
        self.background = background
        self.agtm_params = agtm_params
        self.random_state = random_state
        self.n_jobs = n_jobs
        self.verbose = verbose
        self._done = 0
        self.timings_: dict = {}

    # ------------------------------------------------------------------ parameters
    def get_params(self) -> dict:
        return {k: getattr(self, k) for k in _PARAM_STAGE}

    def set_params(self, **params) -> "MultiManifoldLearner":
        """Change parameters; stages affected by the change are marked stale."""
        for k, v in params.items():
            if k not in _PARAM_STAGE:
                raise ValueError(f"unknown parameter {k!r}; valid: {sorted(_PARAM_STAGE)}")
            setattr(self, k, v)
            self._done = min(self._done, _PARAM_STAGE[k])
        return self

    @property
    def stale_stages(self) -> tuple:
        """Stages that have to be (re)computed."""
        return STAGES[self._done:]

    def _log(self, msg):
        if self.verbose:
            print(f"[manydream] {msg}", flush=True)

    def _validate(self):
        check_radius(self.r)
        if self.graph not in ("crawl", "epsilon"):
            raise ValueError("graph must be 'crawl' or 'epsilon'")
        if self.attach not in ("same_dim", "all"):
            raise ValueError("attach must be 'same_dim' or 'all'")

    def radius_of(self, stage: str) -> float:
        """Radius used by a stage: "dimension", "graphs" or "agtm". The graphs and the density models use
        the radius of the dimensionality index unless they are given their own."""
        base = self.r if self.index_radius is None else self.index_radius
        own = {"dimension": None, "graphs": self.graph_radius, "agtm": self.agtm_radius}[stage]
        return check_radius(base if own is None else own, f"radius of {stage}")

    def _attach(self, radius: float):
        """Attach to every graph the preprocessed points closer than ``radius`` to one of its nodes."""
        from ._util import build_tree

        pre, idx, trees = self.preprocess_, self.dim_result_.index, {}
        for j, gs in self.graphs_.items():
            for g in gs:
                key = j if self.attach == "same_dim" else -1
                if key not in trees:
                    sel = np.flatnonzero(idx == j) if key >= 0 else np.arange(len(pre))
                    trees[key] = (build_tree(np.ascontiguousarray(pre.noisy[sel])), sel)
                tree, back = trees[key]
                g.points = back[np.flatnonzero(tree.radius_union(g.nodes, float(radius)))]

    # ------------------------------------------------------------------ stages
    def run_preprocess(self) -> PreprocessResult:
        t = time.perf_counter()
        self.preprocess_ = resolve(self.preprocess).apply(PreprocessResult.initial(self.X_), float(self.r))
        if len(self.preprocess_) == 0:
            raise ValueError("preprocessing removed every point; decrease min_points or increase r")
        self.timings_["preprocess"] = time.perf_counter() - t
        self._done = 1
        self._log(f"preprocess: kept {len(self.preprocess_)} of {len(self.X_)} points "
                  f"({self.timings_['preprocess']:.2f}s)")
        return self.preprocess_

    def run_dimension(self) -> DimIndexResult:
        if self._done < 1:
            self.run_preprocess()
        t = time.perf_counter()
        rad = self.radius_of("dimension")
        if self.index_preprocess is None:
            self.dim_result_ = dimensionality_index(self.preprocess_.diffused, float(rad),
                                                    smooth_factor=self.smooth_factor,
                                                    min_points=self.dim_min_points,
                                                    density_weight=bool(self.index_density_weight))
        else:
            # estimate the index on a separately preprocessed (typically density-thinned) subset,
            # where dense regions cannot outvote the rest, and carry it to every modelled point
            # from its nearest neighbour in that subset (original coordinates)
            from dataclasses import fields
            from scipy.spatial import cKDTree

            sub = resolve(self.index_preprocess).apply(PreprocessResult.initial(self.X_), float(self.r))
            if len(sub) == 0:
                raise ValueError("index_preprocess removed every point")
            res = dimensionality_index(sub.diffused, float(rad), smooth_factor=self.smooth_factor,
                                       min_points=self.dim_min_points,
                                       density_weight=bool(self.index_density_weight))
            _, nn = cKDTree(sub.noisy).query(self.preprocess_.noisy)
            self.dim_result_ = type(res)(**{f.name: (None if getattr(res, f.name) is None else getattr(res, f.name)[nn])
                                            for f in fields(res)})
            self.index_source_ = {"preprocess": sub, "result": res, "nearest": nn}
        self.dim_index_ = np.zeros(len(self.X_), dtype=int)
        self.dim_index_[self.preprocess_.indices] = self.dim_result_.index
        self.timings_["dimension"] = time.perf_counter() - t
        self._done = 2
        self._log(f"dimension: {self.dim_result_.counts_per_dim()} ({self.timings_['dimension']:.2f}s)")
        return self.dim_result_

    def run_graphs(self) -> dict:
        if self._done < 2:
            self.run_dimension()
        t = time.perf_counter()
        pre, idx = self.preprocess_, self.dim_result_.index
        rad = self.radius_of("graphs")
        d = self.X_.shape[1]
        dims = list(range(1, d)) if self.dims is None else [int(j) for j in np.atleast_1d(self.dims)]
        rng = rng_from(self.random_state if not isinstance(self.random_state, np.random.Generator)
                       else self.random_state)
        self.graphs_, self.discarded_nodes_ = {}, {}
        for j in dims:
            if not 1 <= j <= d:
                raise ValueError(f"dims must lie between 1 and {d}")
            sel = np.flatnonzero(idx == j)
            if len(sel) < max(self.min_residual, 2 * j + 2):
                self.graphs_[j] = []
                continue
            D = np.ascontiguousarray(pre.diffused[sel])
            lost: list = []
            if self.graph == "crawl":
                gs = multi_manifold_crawl(D, rad, j, eta=self.eta, beta=self.beta, min_points=self.min_points,
                                          min_nodes=self.min_nodes, min_residual=self.min_residual,
                                          n_runs=self.n_runs, bridge=self.bridge, random_state=rng,
                                          discarded=lost)
            else:
                gs = epsilon_graph(D, rad, j, angle_threshold=self.angle_threshold,
                                   min_points=self.min_points, min_nodes=self.min_nodes, random_state=rng)
            for g in gs:
                if g.node_index is not None:
                    g.node_index = sel[g.node_index]
            self.graphs_[j] = gs
            self.discarded_nodes_[j] = np.vstack(lost) if lost else np.zeros((0, d))
        self._attach(rad)                                  # noisy points near each graph; indices refer to the preprocessed set
        # A graph can have no noisy point of its dimension within the radius of its nodes (the diffusion moved
        # the points further than that). It is kept, without a density model, unless drop_empty_graphs is set.
        self.n_empty_graphs_ = sum(len(g.points) == 0 for gs in self.graphs_.values() for g in gs)
        if self.drop_empty_graphs:
            for j, gs in self.graphs_.items():
                empty = [g.nodes for g in gs if len(g.points) == 0]
                if empty:
                    self.discarded_nodes_[j] = np.vstack([self.discarded_nodes_.get(j, np.zeros((0, d)))] + empty)
            self.graphs_ = {j: [g for g in gs if len(g.points) > 0] for j, gs in self.graphs_.items()}
        self.timings_["graphs"] = time.perf_counter() - t
        self._done = 3
        self._log("graphs: " + ", ".join(f"{len(v)} of dim {k}" for k, v in self.graphs_.items())
                  + f" ({self.timings_['graphs']:.2f}s)")
        return self.graphs_

    def run_agtm(self) -> list:
        if self._done < 3:
            self.run_graphs()
        t = time.perf_counter()
        pre = self.preprocess_
        self._attach(self.radius_of("agtm"))               # the points on which every density model is fitted
        params = dict(epsilon=self.epsilon)
        params.update(self.agtm_params or {})
        self.manifolds_ = []
        for j, gs in self.graphs_.items():
            for g in gs:
                model, notes = None, []
                if g.n_edges >= 1 and len(g.points) > g.nodes.shape[1]:
                    with warnings.catch_warnings(record=True) as caught:
                        warnings.simplefilter("always", DegenerateModelWarning)
                        model = AGTM(g, **params).fit(pre.noisy[g.points])
                    notes = [str(w.message) for w in caught]
                self.manifolds_.append(Manifold(j, g, model, pre.indices[g.points], notes))
        # the number of a structure, everywhere (labels_, membership, skeleton, viewer): by dimension, then from
        # the one with most attached points to the one with fewest. A graph too small for a density model has no
        # points labelled with it and comes last, so that the numbers of the fitted ones have no gaps.
        self.manifolds_.sort(key=lambda m: (m.agtm is None, m.dim, -m.n_points))
        fitted = [m for m in self.manifolds_ if m.agtm is not None]
        self.model_ = None
        self.labels_ = np.full(len(self.X_), -1, dtype=int)
        if fitted:
            bounds = (self.X_.min(0), self.X_.max(0)) if self.background > 0 else None
            self.model_ = MultiManifoldModel([m.agtm for m in fitted], background=self.background, bounds=bounds)
            # label attached points by their most probable manifold among those they are attached to
            best = np.full(len(self.X_), -np.inf)
            pos = {id(m): i for i, m in enumerate(fitted)}
            for k, m in enumerate(self.manifolds_):
                if m.agtm is None:
                    continue
                w = self.model_.weights_[pos[id(m)]]
                s = np.log(max(w, 1e-300)) + m.agtm.score_samples(self.X_[m.point_indices])
                upd = s > best[m.point_indices]
                self.labels_[m.point_indices[upd]] = k
                best[m.point_indices[upd]] = s[upd]
        self.timings_["agtm"] = time.perf_counter() - t
        self._done = 4
        self._log(f"agtm: {len(fitted)} models ({self.timings_['agtm']:.2f}s)")
        n_bad = sum(len(m.agtm.diagnostics_["degenerate"]) for m in fitted)
        if n_bad:
            n_all = sum(m.graph.n_nodes for m in fitted)
            warnings.warn(f"{n_bad} of {n_all} mixture components were flagged as degenerate and handled "
                          f"according to on_degenerate; see manifold.agtm.diagnostics_",
                          DegenerateModelWarning, stacklevel=3)
        return self.manifolds_

    # ------------------------------------------------------------------ driver
    def set_data(self, X) -> "MultiManifoldLearner":
        """Attach data without computing anything; use :meth:`run` to compute stage by stage."""
        self.X_ = as_points(X)
        self._done = 0
        self.timings_ = {}
        return self

    def fit(self, X) -> "MultiManifoldLearner":
        """Run the whole pipeline on ``X`` (n_samples, n_features)."""
        self._validate()
        self.set_data(X)
        return self.run(until="agtm")

    def run(self, until: str = "agtm") -> "MultiManifoldLearner":
        """Compute the stale stages up to and including ``until``."""
        if not hasattr(self, "X_"):
            raise RuntimeError("call fit(X) first")
        if until not in STAGES:
            raise ValueError(f"until must be one of {STAGES}")
        self._validate()
        set_num_threads(self.n_jobs)
        steps = (self.run_preprocess, self.run_dimension, self.run_graphs, self.run_agtm)
        for k in range(self._done, STAGES.index(until) + 1):
            steps[k]()
        return self

    def refit(self, from_stage: str | None = None, **params) -> "MultiManifoldLearner":
        """Change parameters and recompute only what depends on them.

        ``from_stage`` forces recomputation from that stage even if no parameter changed.
        """
        self.set_params(**params)
        if from_stage is not None:
            if from_stage not in STAGES:
                raise ValueError(f"from_stage must be one of {STAGES}")
            self._done = min(self._done, STAGES.index(from_stage))
        return self.run()

    # ------------------------------------------------------------------ inference
    def _model(self) -> MultiManifoldModel:
        if getattr(self, "model_", None) is None:
            raise RuntimeError("no fitted manifold model available")
        return self.model_

    def score_samples(self, X) -> np.ndarray:
        """Log density of new points under the combined model."""
        return self._model().score_samples(X)

    def score(self, X) -> float:
        return self._model().score(X)

    def predict_proba(self, X) -> np.ndarray:
        return self._model().predict_proba(X)

    def predict(self, X) -> np.ndarray:
        """Most probable manifold (index into the fitted manifolds; -1 = background)."""
        return self._model().predict(X)

    def summary(self) -> str:
        """Human-readable summary of the fitted pipeline."""
        if not hasattr(self, "X_"):
            return "MultiManifoldLearner (not fitted)"
        n, d = self.X_.shape
        lines = [f"MultiManifoldLearner: {n} points in {d}-D, r = {self.r:g}"]
        rad = {k: self.radius_of(k) for k in ("dimension", "graphs", "agtm")}
        if any(v != self.r for v in rad.values()):
            lines.append("  radii      : " + ", ".join(f"{k} {v:g}" for k, v in rad.items()))
        if self._done >= 1:
            lines.append(f"  preprocess : kept {len(self.preprocess_)} points ({len(self.preprocess_) / n:.1%})")
        if self._done >= 2:
            c = self.dim_result_.counts_per_dim()
            lines.append("  dimension  : " + ", ".join(f"{v} x {k}-D" if k else f"{v} undetermined"
                                                      for k, v in sorted(c.items())))
        if self._done >= 3:
            lines.append("  graphs     : " + ", ".join(f"{len(v)} of dim {k}" for k, v in self.graphs_.items()))
        if self._done >= 4:
            for k, m in enumerate(self.manifolds_):
                nd = 0 if m.agtm is None else len(m.agtm.diagnostics_["degenerate"])
                flag = f"  [{nd} degenerate component{'s' if nd != 1 else ''}]" if nd else ""
                lines.append(f"  manifold {k:<2d}: {m!r}{flag}")
        if self.stale_stages:
            lines.append(f"  stale      : {', '.join(self.stale_stages)}")
        return "\n".join(lines)

    def __repr__(self) -> str:
        return f"MultiManifoldLearner(r={self.r!r}, graph={self.graph!r}, preprocess={self.preprocess!r})"
