"""Results in the form they are used: skeletons, membership probabilities, validation.

* :func:`skeleton` / :func:`save_skeleton` – the nodes and edges of every fitted structure;
* :func:`membership` / :func:`save_membership` – for every point, the probability of belonging
  to each structure or to none of them (the background); :func:`iter_membership` gives it a
  block of points at a time, for data too large for the full table;
* :func:`save_diffused` – the points the preprocessing kept, at the positions it moved them to;
* :func:`point_status` – for every point, whether it ended in a structure and, if not, the stage
  at which it was lost;
* :func:`validate` – comparison with known labels: how well noise is told from structure
  (false positives and negatives), and how well each true manifold is recovered.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from ._util import as_points
from .agtm import MultiManifoldModel

__all__ = ["skeleton", "save_skeleton", "membership", "iter_membership", "save_membership", "membership_layout", "check_compact_membership",
           "save_diffused", "point_status", "STATUS", "validate",
           "ValidationReport"]


STATUS = ("in a structure", "removed by the filter", "no dimensionality index", "dimension not extracted",
          "grown but too small", "not reached by a graph")


def point_status(learner) -> np.ndarray:
    """For every point of the data, where it ended in the pipeline (an index into :data:`STATUS`).

    0. *in a structure*: attached to a graph that was kept (after the AGTM stage: assigned to a
       structure in ``labels_``).
    1. *removed by the filter*: not kept by the preprocessing.
    2. *no dimensionality index*: kept, but its neighbourhood was too small for an index.
    3. *dimension not extracted*: its index is a dimension that was not asked for in ``dims``.
    4. *grown but too small*: within the graph radius of a node that crawling placed, in a piece
       that was discarded because it had fewer than ``min_nodes`` nodes (after merging and
       bridging, when those are on). Lowering ``min_nodes`` or raising ``bridge`` recovers these.
    5. *not reached by a graph*: its index was right, but no node was placed near it: crawling
       could not start or continue there (fewer than ``min_points`` points within the radius, or
       a gap longer than a step).

    Needs the graphs stage. The discarded pieces are recorded for ``graph="crawl"`` only; with the
    epsilon-graph every point that is not in a structure and has the right index is given 5.
    """
    from ._util import build_tree

    if getattr(learner, "_done", 0) < 3:
        raise ValueError("run the learner to the 'graphs' stage first")
    pre, idx = learner.preprocess_, np.asarray(learner.dim_result_.index)
    n = len(learner.X_)
    status = np.full(n, 1, dtype=np.int8)
    local = np.full(len(idx), 5, dtype=np.int8)
    local[idx == 0] = 2
    local[(idx > 0) & ~np.isin(idx, list(learner.graphs_))] = 3
    rad = learner.radius_of("graphs")
    for j, nodes in getattr(learner, "discarded_nodes_", {}).items():
        sel = np.flatnonzero(idx == j)
        if len(nodes) and len(sel):
            near = build_tree(np.ascontiguousarray(pre.noisy[sel])).radius_union(np.ascontiguousarray(nodes), float(rad))
            local[sel[near.astype(bool)]] = 4
    for gs in learner.graphs_.values():
        for g in gs:
            local[g.points] = 0
    status[pre.indices] = local
    if learner._done >= 4:
        status[np.asarray(learner.labels_) >= 0] = 0
    return status


def save_diffused(learner, path, names=None, scaling=None, block: int = 200_000) -> Path:
    """Write the points kept by the preprocessing, at their diffused positions, as a CSV file.

    One row per kept point: ``row`` (its row in the data given to the learner), then, when the
    later stages have run, ``dim_index`` and ``manifold`` (as in ``learner.dim_index_`` and
    ``learner.labels_``), then the diffused coordinates. The original positions are the rows
    ``row`` of the data. ``names`` are the column names of the coordinates (default ``x1``, ...).
    ``scaling=(mean, std)`` writes ``diffused * std + mean``: use it when the learner was fitted
    on standardised features and the file should be in the units of the table.
    """
    pre = getattr(learner, "preprocess_", None)
    if pre is None:
        raise ValueError("the learner has not been preprocessed; run it to the 'preprocess' stage first")
    D, rows = np.asarray(pre.diffused), np.asarray(pre.indices)
    names = list(names) if names is not None else [f"x{k + 1}" for k in range(D.shape[1])]
    if len(names) != D.shape[1]:
        raise ValueError("names must have one entry per feature")
    done = getattr(learner, "_done", 4)
    extra = [("dim_index", learner.dim_index_)] if done >= 2 else []
    extra += [("manifold", learner.labels_)] if done >= 4 else []
    path = Path(path)
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(",".join(["row"] + [n for n, _ in extra] + [f"{n}_diffused" for n in names]) + "\n")
        for a in range(0, len(D), block):
            z = slice(a, a + block)
            P = D[z] if scaling is None else D[z] * np.asarray(scaling[1]) + np.asarray(scaling[0])
            np.savetxt(fh, np.column_stack([rows[z]] + [np.asarray(v)[rows[z]] for _, v in extra] + [P]), delimiter=",",
                       fmt=["%d"] * (1 + len(extra)) + ["%.10g"] * D.shape[1])
    return path


def _fitted(learner):
    ms = [m for m in getattr(learner, "manifolds_", []) if m.agtm is not None]
    if not ms:
        raise ValueError("the learner has no fitted manifolds; run it to the 'agtm' stage first")
    return ms


def skeleton(learner, fitted: bool = True) -> dict:
    """Nodes and edges of every structure.

    ``fitted=True`` (default) gives the node positions after the model was trained, which lie
    on the mean curve or surface of the noisy data; ``False`` gives the crawled graph.
    Returns ``nodes`` (structured array: structure, node, dim, then one field per coordinate)
    and ``edges`` (structure, node_a, node_b, length).
    """
    ms = _fitted(learner)
    d = ms[0].graph.nodes.shape[1]
    names = [f"x{k + 1}" for k in range(d)]
    nrows, erows = [], []
    for k, m in enumerate(ms):
        P = m.agtm.means_ if fitted else m.graph.nodes
        E = np.asarray(m.graph.edges).reshape(-1, 2)
        nrows += [(k, i, m.dim, *p) for i, p in enumerate(P)]
        erows += [(k, int(a), int(b), float(np.linalg.norm(P[a] - P[b]))) for a, b in E]
    nodes = np.array(nrows, dtype=[("structure", int), ("node", int), ("dim", int)] + [(n, float) for n in names])
    edges = np.array(erows, dtype=[("structure", int), ("node_a", int), ("node_b", int), ("length", float)])
    return {"nodes": nodes, "edges": edges}


def _write(path, arr):
    cols = arr.dtype.names
    fmt = ["%d" if arr.dtype[c].kind in "iu" else "%.8g" for c in cols]
    np.savetxt(path, np.column_stack([arr[c] for c in cols]), delimiter=",", header=",".join(cols), comments="", fmt=fmt)


def save_skeleton(learner, prefix, fitted: bool = True) -> tuple:
    """Write ``<prefix>_nodes.csv`` and ``<prefix>_edges.csv``; returns the two paths."""
    sk = skeleton(learner, fitted)
    a, b = Path(f"{prefix}_nodes.csv"), Path(f"{prefix}_edges.csv")
    _write(a, sk["nodes"])
    _write(b, sk["edges"])
    return a, b


def _model(learner, background):
    ms = _fitted(learner)
    bg = float(learner.background if background is None else background) or 0.05
    lo, hi = learner.X_.min(0), learner.X_.max(0)
    model = MultiManifoldModel([m.agtm for m in ms], weights=[m.n_points for m in ms], background=bg, bounds=(lo, hi))
    # the box each structure can reach: its nodes, enlarged by the distance beyond which its components are
    # cut off. Outside it the structure has no density at all, so it is not evaluated there.
    reach = []
    for m in model.models:
        r = getattr(m, "_radii", None)
        reach.append(None if r is None else (m.means_.min(0) - float(np.max(r)), m.means_.max(0) + float(np.max(r))))
    return model, reach, bg, lo, hi


def _far_value(m) -> float:
    """What a structure's model returns for a point beyond the reach of all its components."""
    far = (m.means_.max(0) + 1e3 * (1.0 + np.ptp(m.means_, axis=0).max() + float(np.max(m._radii))))[None]
    return float(m.score_samples(far)[0])


def iter_membership(learner, X=None, background: float | None = None, block: int = 20_000, top: int | None = None):
    """Membership of the points, a block of points at a time.

    The full table has one cell per point and structure; with many points and structures it does
    not fit in memory, although nearly all of its cells are zero. This yields, for consecutive
    blocks of at most ``block`` points (fewer when there are many structures), a dictionary with
    ``start`` (index of the first point of the block), ``structure``, ``on_structure``,
    ``log_density``, ``p_background`` and either ``proba`` (block, structures + 1) or, when
    ``top`` is given, ``top_structure`` and ``top_proba`` (block, top): the ``top`` most probable
    structures of every point and their probabilities (-1 and 0 where a point has fewer), with
    ``p_other``, the probability on the structures that are not listed (0 when ``top`` is enough).
    See :func:`membership` for the model.
    """
    from scipy.special import logsumexp

    model, reach, bg, lo, hi = _model(learner, background)
    X = learner.X_ if X is None else as_points(X)
    K = len(model.models)
    far = [None if r is None else _far_value(m) for m, r in zip(model.models, reach)]
    step = int(max(1, min(block, 4_000_000 // (K + 1))))           # a block of the table stays near 32 MB
    for a in range(0, len(X), step):
        Z = X[a:a + step]
        P = np.empty((len(Z), K + 1))
        for k, (m, w, r) in enumerate(zip(model.models, model.weights_, reach)):
            if w <= 0:
                P[:, k] = -np.inf
            elif r is None:
                P[:, k] = np.log(w) + m.score_samples(Z)
            else:
                near = ((Z >= r[0]) & (Z <= r[1])).all(1)
                P[:, k] = np.log(w) + far[k]
                if near.any():
                    P[near, k] = np.log(w) + m.score_samples(Z[near])
        inside = ((Z >= lo) & (Z <= hi)).all(1)
        P[:, K] = np.where(inside, model._log_bg, -np.inf)
        logd = logsumexp(P, axis=1)
        with np.errstate(invalid="ignore"):
            P -= logd[:, None]
            np.exp(P, out=P)
        P[~np.isfinite(P)] = 0.0
        P[~inside] = 0.0                                             # beyond the extent of the data: no structure can
        P[~inside, K] = 1.0                                          # claim the point
        lab = np.argmax(P, axis=1)
        lab[lab == K] = -1
        out = {"start": a, "structure": lab, "on_structure": 1.0 - P[:, K], "p_background": P[:, K].copy(),
               "log_density": logd, "background": bg, "n_structures": K}
        if top is None:
            out["proba"] = P
        else:
            t = int(min(top, K))
            S = P[:, :K]
            idx = np.argpartition(S, K - t, axis=1)[:, K - t:] if t < K else np.tile(np.arange(K), (len(S), 1))
            val = np.take_along_axis(S, idx, axis=1)
            order = np.argsort(-val, axis=1, kind="stable")
            idx, val = np.take_along_axis(idx, order, axis=1), np.take_along_axis(val, order, axis=1)
            idx[val <= 0] = -1
            out["top_structure"], out["top_proba"] = idx, val
            out["p_other"] = np.clip(out["on_structure"] - val.sum(1), 0.0, None)     # on structures not listed
        yield out


def membership(learner, X=None, background: float | None = None) -> dict:
    """Probability that each point belongs to each structure, or to none.

    The structures form a mixture, weighted by their numbers of points, with a uniform
    background over the extent of the data. ``background`` is its prior weight; by default the
    learner's own value, or 0.05 if that is zero (without a background every point is forced
    onto some structure). Points outside the extent of the training data are background. Returns ``proba`` (n, structures + 1; the last column is the
    background), ``structure`` (most probable one, -1 for background), ``on_structure``
    (1 - background probability) and ``log_density``.

    ``proba`` is a full table, points x structures. For many points and structures use
    :func:`iter_membership` or :func:`save_membership`, which never hold it.
    """
    parts = list(iter_membership(learner, X, background))
    cat = lambda k: np.concatenate([p[k] for p in parts])          # noqa: E731
    return {"proba": cat("proba"), "structure": cat("structure"), "on_structure": cat("on_structure"),
            "log_density": cat("log_density"), "background": parts[0]["background"]}


def membership_layout(n_structures: int, layout: str = "auto") -> str:
    """The layout :func:`save_membership` writes: ``"wide"`` up to 50 structures, ``"compact"`` above."""
    if layout not in ("auto", "wide", "compact"):
        raise ValueError("layout must be 'auto', 'wide' or 'compact'")
    return layout if layout != "auto" else ("wide" if n_structures <= 50 else "compact")


def save_membership(learner, path, X=None, background: float | None = None, layout: str = "auto", top: int = 3) -> Path:
    """Write the membership table as CSV: one line per point, a block of points at a time.

    ``layout="wide"``: one column per structure (``p_structure_k``). The file grows with points x
    structures. ``layout="compact"``: the ``top`` most probable structures of every point and
    their probabilities (``structure_1, p_1, ...``; -1 and 0 where a point has fewer), with the
    log density and ``p_other``, the probability on the structures that are not listed: where it
    is not negligible, ``top`` is too small for that point. The size of the file does not depend
    on the number of structures. ``"auto"`` (default) is
    wide up to 50 structures and compact above. Both start with ``row, structure,
    p_on_structure, p_background``.
    """
    K = len(_fitted(learner))
    wide = membership_layout(K, layout) == "wide"
    t = int(min(max(top, 1), K))
    head = ["row", "structure", "p_on_structure", "p_background"]
    head += [f"p_structure_{k}" for k in range(K)] if wide else ["log_density", "p_other"] + [f"{c}_{j + 1}" for j in range(t) for c in ("structure", "p")]
    fmt = ["%d", "%d", "%.6g", "%.6g"] + (["%.6g"] * K if wide else ["%.6g", "%.6g"] + ["%d", "%.6g"] * t)
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(",".join(head) + "\n")
        for b in iter_membership(learner, X, background, top=None if wide else t):
            cols = [b["start"] + np.arange(len(b["structure"])), b["structure"], b["on_structure"], b["p_background"]]
            if wide:
                cols.append(b["proba"][:, :-1])
            else:
                both = np.empty((len(b["structure"]), 2 * t))
                both[:, 0::2], both[:, 1::2] = b["top_structure"], b["top_proba"]
                cols += [b["log_density"], b["p_other"], both]
            np.savetxt(fh, np.column_stack(cols), delimiter=",", fmt=fmt)
    return Path(path)


def check_compact_membership(path, tolerance: float = 1e-3) -> dict:
    """Whether a compact membership file keeps enough structures per point.

    Reads the column ``p_other`` and returns its largest value (``max_p_other``), the number of
    points where it exceeds ``tolerance`` (``points_above``), the number of points (``points``)
    and the number of structures the file keeps per point (``top``). If ``points_above`` is not 0,
    write the file again with a larger ``top``.
    """
    with open(path, encoding="utf-8") as fh:
        head = fh.readline().strip().split(",")
    if "p_other" not in head:
        raise ValueError("this is not a compact membership file (no column p_other)")
    v = np.loadtxt(path, delimiter=",", skiprows=1, usecols=head.index("p_other"), ndmin=1)
    return {"max_p_other": float(v.max()) if len(v) else 0.0, "points_above": int((v > tolerance).sum()), "points": len(v),
            "top": sum(1 for h in head if h.startswith("structure_"))}


@dataclass
class ValidationReport:
    """Outcome of :func:`validate`."""

    detection: dict                       # noise against structure: counts, precision, recall
    manifolds: list = field(default_factory=list)   # one dict per true manifold
    spurious: list = field(default_factory=list)    # predicted structures made mostly of noise

    def __str__(self) -> str:
        d = self.detection
        out = ["Noise against structure",
               f"  true positives  {d['tp']:>8,d}   points of a manifold assigned to a structure",
               f"  false negatives {d['fn']:>8,d}   points of a manifold left out",
               f"  false positives {d['fp']:>8,d}   noise points assigned to a structure",
               f"  true negatives  {d['tn']:>8,d}   noise points left out",
               f"  precision {d['precision']:.3f}   recall {d['recall']:.3f}   F1 {d['f1']:.3f}", "",
               "Each true manifold                 points   recall  purity  pieces  matched structure"]
        for m in self.manifolds:
            out.append(f"  {str(m['name'])[:28]:28s} {m['points']:>8,d}   {m['recall']:6.3f}  {m['purity']:6.3f}  {m['pieces']:>6d}  "
                       + ("none" if m["structure"] < 0 else str(m["structure"])))
        if self.spurious:
            out += ["", "Structures made mostly of noise: " + ", ".join(f"{s['structure']} ({s['points']:,d} points, {s['noise_share']:.0%} noise)"
                                                                      for s in self.spurious)]
        return "\n".join(out)


def validate(predicted, truth, names=None, min_piece: float = 0.05) -> ValidationReport:
    """Compare an assignment of points to structures with known labels.

    Parameters
    ----------
    predicted : (n,) int
        Structure of every point, -1 (or any negative value) for points left out, e.g.
        ``learner.labels_`` or ``membership(learner)["structure"]``.
    truth : (n,) int
        True label of every point: 0 for noise, ``k >= 1`` for the k-th manifold (as in
        :class:`manydream.datasets.Dataset`).
    names : list, optional
        Names of the true labels (index 0 is the noise).
    min_piece : float
        A predicted structure counts as a piece of a true manifold if it holds at least this
        share of the manifold's points.

    The report gives, for noise against structure, the four counts with precision and recall;
    and for every true manifold its best-matching structure, the share of the manifold found
    there (recall), the share of that structure made of the manifold (purity), and into how
    many pieces the manifold was split.
    """
    pred, truth = np.asarray(predicted).astype(int), np.asarray(truth).astype(int)
    if pred.shape != truth.shape:
        raise ValueError("predicted and truth must have the same length")
    on, real = pred >= 0, truth > 0
    tp, fp, fn, tn = int((on & real).sum()), int((on & ~real).sum()), int((~on & real).sum()), int((~on & ~real).sum())
    prec = tp / max(tp + fp, 1)
    rec = tp / max(tp + fn, 1)
    det = dict(tp=tp, fp=fp, fn=fn, tn=tn, precision=prec, recall=rec, f1=2 * prec * rec / max(prec + rec, 1e-300))
    structures = np.unique(pred[on])
    size = {int(s): int((pred == s).sum()) for s in structures}
    rows = []
    for k in np.unique(truth[real]):
        mine = truth == k
        n = int(mine.sum())
        share = {int(s): int((mine & (pred == s)).sum()) for s in structures}
        best = max(share, key=share.get) if share and max(share.values()) > 0 else -1
        rows.append(dict(label=int(k), name=names[int(k)] if names is not None else f"manifold {int(k)}", points=n, structure=best,
                         recall=share[best] / n if best >= 0 else 0.0, purity=share[best] / size[best] if best >= 0 else 0.0,
                         pieces=sum(1 for v in share.values() if v >= min_piece * n), found=sum(share.values()) / n))
    spurious = [dict(structure=s, points=size[s], noise_share=float(((pred == s) & ~real).sum() / size[s]))
                for s in size if ((pred == s) & ~real).sum() > 0.5 * size[s]]
    return ValidationReport(det, rows, spurious)
