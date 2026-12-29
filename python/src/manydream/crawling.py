"""Manifold crawling (paper sections 3.2 and 4.2) and the graph container shared by all stages."""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
from scipy import sparse
from scipy.sparse import csgraph

from ._util import as_points, build_tree, check_radius, rng_from

__all__ = ["ManifoldGraph", "crawl", "multi_manifold_crawl", "aggregate_graphs", "attach_points"]


@dataclass(eq=False)
class ManifoldGraph:
    """Skeleton of one manifold: an abstract graph and its embedding in data space.

    Attributes
    ----------
    nodes : (K, d) array
        Embedded node positions.
    edges : (E, 2) int array
        Undirected edges between node indices.
    dim : int
        Intrinsic dimension j of the manifold.
    frames : (K, j, d) array or None
        Orthonormal tangent frame at every node (rows span the local tangent space).
    node_index : (K,) int array or None
        Row of each node in the point set that was crawled.
    points : (n,) int array or None
        Rows of the noisy data set attached to this manifold.
    """

    nodes: np.ndarray
    edges: np.ndarray
    dim: int
    frames: np.ndarray | None = None
    node_index: np.ndarray | None = None
    points: np.ndarray | None = None
    meta: dict = field(default_factory=dict)

    def __post_init__(self):
        self.nodes = np.ascontiguousarray(self.nodes, dtype=float)
        self.edges = np.asarray(self.edges, dtype=np.int64).reshape(-1, 2)

    @property
    def n_nodes(self) -> int:
        return len(self.nodes)

    @property
    def n_edges(self) -> int:
        return len(self.edges)

    @property
    def edge_lengths(self) -> np.ndarray:
        return np.linalg.norm(self.nodes[self.edges[:, 0]] - self.nodes[self.edges[:, 1]], axis=1)

    @property
    def degree(self) -> np.ndarray:
        return np.bincount(self.edges.ravel(), minlength=self.n_nodes)

    def adjacency(self, weighted: bool = False) -> sparse.csr_matrix:
        """Symmetric sparse adjacency matrix (edge lengths as weights if ``weighted``)."""
        w = self.edge_lengths if weighted else np.ones(self.n_edges)
        i, j = self.edges.T
        A = sparse.coo_matrix((np.r_[w, w], (np.r_[i, j], np.r_[j, i])), shape=(self.n_nodes,) * 2)
        return A.tocsr()

    def components(self) -> list["ManifoldGraph"]:
        """Split into connected components."""
        n, lab = csgraph.connected_components(self.adjacency(), directed=False)
        if n <= 1:
            return [self]
        out = []
        for c in range(n):
            keep = np.flatnonzero(lab == c)
            remap = -np.ones(self.n_nodes, dtype=np.int64)
            remap[keep] = np.arange(len(keep))
            e = self.edges[(lab[self.edges[:, 0]] == c)]
            out.append(ManifoldGraph(self.nodes[keep], remap[e], self.dim,
                                     None if self.frames is None else self.frames[keep],
                                     None if self.node_index is None else self.node_index[keep],
                                     meta=dict(self.meta)))
        return out

    def total_length(self) -> float:
        return float(self.edge_lengths.sum())

    def to_networkx(self):
        """Return a ``networkx.Graph`` with node attribute ``pos`` and edge attribute ``length``."""
        import networkx as nx

        G = nx.Graph()
        for k, p in enumerate(self.nodes):
            G.add_node(k, pos=p)
        for (a, b), w in zip(self.edges, self.edge_lengths):
            G.add_edge(int(a), int(b), length=float(w))
        return G

    def __repr__(self) -> str:
        n = "?" if self.points is None else len(self.points)
        return f"ManifoldGraph(dim={self.dim}, nodes={self.n_nodes}, edges={self.n_edges}, points={n})"


def crawl(X, r: float, dim: int, *, seed: int | None = None, eta: float = 0.75, beta: float = 0.4,
          min_points: int = 5, max_nodes: int | None = None, random_state=None, tree=None,
          alive=None) -> ManifoldGraph:
    """Crawl a single manifold of intrinsic dimension ``dim`` through the point cloud ``X``.

    Starting from ``seed`` the graph grows along the local tangent spaces: each node proposes
    ``2 * dim`` candidates at distance ``eta * r`` along its (transported) tangent frame; a
    candidate within ``beta * r`` of an existing node is merged with it, otherwise it becomes a
    new node. Every node has at most ``2 * dim`` edges.

    ``alive`` (optional uint8 mask, modified in place) restricts the points that may become nodes.
    """
    X = as_points(X)
    r = check_radius(r)
    n, d = X.shape
    if not 1 <= dim <= d:
        raise ValueError(f"dim must be between 1 and {d}")
    if not (0 < beta < eta <= 1):
        raise ValueError("parameters must satisfy 0 < beta < eta <= 1")
    tree = tree if tree is not None else build_tree(X)
    if alive is None:
        alive = np.ones(n, dtype=np.uint8)
    if seed is None:
        cand = np.flatnonzero(alive)
        if len(cand) == 0:
            raise ValueError("no points left to crawl")
        seed = int(rng_from(random_state).choice(cand))
    node_of = np.full(n, -1, dtype=np.int64)
    idx, edges, frames = tree.crawl(int(seed), alive, node_of, r, int(dim), float(eta), float(beta),
                                    int(min_points), int(max_nodes or np.iinfo(np.int64).max))
    return ManifoldGraph(X[idx], edges, int(dim), frames, idx)


def attach_points(graph: ManifoldGraph, noisy, r: float, tree=None, restrict=None) -> np.ndarray:
    """Rows of ``noisy`` lying within ``r`` of a node of ``graph`` (optionally among ``restrict``)."""
    tree = tree if tree is not None else build_tree(as_points(noisy))
    mask = tree.radius_union(graph.nodes, r).astype(bool)
    if restrict is not None:
        mask &= restrict
    return np.flatnonzero(mask)


def multi_manifold_crawl(diffused, r: float, dim: int, *, noisy=None, eta: float = 0.75,
                         beta: float = 0.4, min_points: int = 5, min_nodes: int | None = None,
                         min_residual: int = 20, n_runs: int = 1, bridge: float = 0.0,
                         random_state=None, discarded: list | None = None) -> list[ManifoldGraph]:
    """Extract all manifolds of intrinsic dimension ``dim`` from a diffused point set.

    Crawling is restarted from random seeds on the points not yet explained until fewer than
    ``min_residual`` remain. After each crawl the points within ``r`` of the new graph are
    removed. Graphs with fewer than ``min_nodes`` (default ``4 * dim + 4``) nodes are discarded.
    If ``noisy`` (row-aligned with ``diffused``) is given, each graph gets the indices of the
    noisy points within ``r`` of its nodes in ``graph.points``.

    The result of one run depends on the random order of the seeds: a crawl that starts at an
    unlucky place can stay below ``min_nodes`` and is discarded, and the points it used are not
    visited again. With ``n_runs > 1`` the whole procedure is repeated with different seed
    orders and the graphs of all runs, including the short ones, are merged by
    :func:`aggregate_graphs`; graphs that partly overlap become one graph, which may then have
    junctions. ``n_runs=1`` is the single run of the paper.

    A crawl also stops where the points thin out: a gap without enough points within ``r``
    ends it, and what lies beyond is often shorter than ``min_nodes`` and lost. With
    ``bridge > 0`` the short graphs are kept as well and a free end of a graph is joined to the
    nearest node of another graph that lies ahead of it within ``bridge * r``; ``min_nodes`` is
    applied after joining. ``bridge=0`` (default) joins nothing.

    If a list is passed as ``discarded``, the node positions of everything that was grown but
    not kept because it stayed below ``min_nodes`` are appended to it (one array per piece).
    """
    D = as_points(diffused)
    r = check_radius(r)
    n = len(D)
    if min_nodes is None:
        min_nodes = 4 * dim + 4
    n_runs = int(n_runs)
    if n_runs < 1:
        raise ValueError("n_runs must be at least 1")
    if bridge < 0:
        raise ValueError("bridge must not be negative")
    merge = n_runs > 1 or bridge > 0
    rng = rng_from(random_state)
    tree = build_tree(D)
    big = np.iinfo(np.int64).max
    found: list[ManifoldGraph] = []
    for _ in range(n_runs):
        alive = np.ones(n, dtype=np.uint8)
        node_of = np.full(n, -1, dtype=np.int64)
        remaining = n
        for seed in rng.permutation(n):
            if remaining < min_residual:
                break
            if not alive[seed]:
                continue
            idx, edges, frames = tree.crawl(int(seed), alive, node_of, r, int(dim), float(eta), float(beta),
                                            int(min_points), big)
            if len(idx) >= min_nodes:
                alive[tree.radius_union(D[idx], r).astype(bool)] = 0
                found.append(ManifoldGraph(D[idx], edges, int(dim), frames, idx))
            elif merge and len(idx):
                found.append(ManifoldGraph(D[idx], edges, int(dim), frames, idx))   # may join others when merged
            elif len(idx) and discarded is not None:
                discarded.append(D[idx].copy())
            remaining = int(alive.sum()) if len(idx) else remaining - 1
    graphs = aggregate_graphs(found, eta * r, min_nodes=min_nodes, bridge=bridge * r, dropped=discarded) if merge else found
    graphs.sort(key=lambda g: -g.n_nodes)
    if noisy is not None:
        Q = as_points(noisy, "noisy")
        if len(Q) != n:
            raise ValueError("noisy and diffused must be row-aligned")
        qt = build_tree(Q)
        for g in graphs:
            g.points = attach_points(g, Q, r, qt)
    return graphs


def aggregate_graphs(graphs, cover: float, *, min_nodes: int = 1, bridge: float = 0.0,
                     bridge_cos: float = 0.7, dropped: list | None = None) -> list[ManifoldGraph]:
    """Merge graphs of the same dimension that partly overlap, e.g. from repeated crawling.

    The graphs are taken from the largest to the smallest. A node closer than ``cover`` to a node
    already accepted repeats known structure and is dropped; the remaining nodes of the graph
    are new and are added with their edges. Where an edge of the graph leads from a new node to
    a dropped one, the new node is joined to the accepted node nearest to the dropped one, so a
    graph that continues or branches off accepted structure becomes part of it. The result is
    the list of connected pieces with at least ``min_nodes`` nodes; a node can have more
    neighbours than crawling alone allows (a junction).

    ``cover`` should be about the node spacing of the graphs (``eta * r`` for crawling).

    With ``bridge > 0`` (a distance) gaps are closed after merging: every free end (a node with
    at most one neighbour) is joined to the nearest node of another piece that is closer than
    ``bridge`` and lies ahead of it, i.e. the direction to that node makes an angle with cosine
    above ``bridge_cos`` with the direction in which the graph arrives at its end (for a single
    node: with its tangent, either way). This is meant for filaments (dimension 1).
    """
    from scipy.spatial import cKDTree

    graphs = sorted((g for g in graphs if g.n_nodes), key=lambda g: -g.n_nodes)
    if not graphs:
        return []
    dim = graphs[0].dim
    if any(g.dim != dim for g in graphs):
        raise ValueError("all graphs must have the same dimension")
    has_frames = all(g.frames is not None for g in graphs)
    has_index = all(g.node_index is not None for g in graphs)
    P, F, I, E = [], [], [], []                       # accepted nodes, frames, rows, edges
    total = 0
    for g in graphs:
        k = g.n_nodes
        if total:
            dist, near = cKDTree(np.vstack(P)).query(g.nodes)
            new = dist >= cover
        else:
            near, new = np.zeros(k, dtype=np.int64), np.ones(k, dtype=bool)
        if not new.any():
            continue
        ident = np.where(new, total + np.cumsum(new) - 1, near)       # accepted number of every node
        e = ident[g.edges]
        e = e[(new[g.edges].any(axis=1)) & (e[:, 0] != e[:, 1])]      # edges between dropped nodes exist already
        P.append(g.nodes[new])
        if has_frames:
            F.append(np.asarray(g.frames)[new])
        if has_index:
            I.append(np.asarray(g.node_index)[new])
        E.append(e)
        total += int(new.sum())
    P = np.vstack(P)
    E = np.unique(np.sort(np.vstack(E), axis=1), axis=0) if sum(len(e) for e in E) else np.zeros((0, 2), dtype=np.int64)
    F = np.concatenate(F) if has_frames else None
    I = np.concatenate(I) if has_index else None
    n_comp, comp = _components(E, total)
    n_bridges = 0
    if bridge > 0 and n_comp > 1:
        links = _bridges(P, E, comp, F, float(bridge), float(bridge_cos))
        if len(links):
            before = len(E)
            E = np.unique(np.vstack([E, np.sort(links, axis=1)]), axis=0)
            n_bridges = len(E) - before
            n_comp, comp = _components(E, total)
    out = []
    for c in range(n_comp):
        rows = np.flatnonzero(comp == c)
        if len(rows) < min_nodes:
            if dropped is not None:                   # node positions of a piece that stayed too small
                dropped.append(P[rows].copy())
            continue
        renum = np.full(total, -1, dtype=np.int64)
        renum[rows] = np.arange(len(rows))
        ee = renum[E[comp[E[:, 0]] == c]] if len(E) else E
        out.append(ManifoldGraph(P[rows], ee, int(dim), None if F is None else F[rows],
                                 None if I is None else I[rows],
                                 meta={"aggregated": True, "n_input_graphs": len(graphs), "n_bridges": n_bridges}))
    out.sort(key=lambda g: -g.n_nodes)
    return out


def _components(E, total):
    adj = sparse.coo_matrix((np.ones(len(E)), (E[:, 0], E[:, 1])), shape=(total, total))
    return csgraph.connected_components(adj, directed=False)


def _bridges(P, E, comp, F, reach, cos_min):
    """Edges that join free ends to the nearest node ahead of them in another piece."""
    from scipy.spatial import cKDTree

    total = len(P)
    deg = np.bincount(E.ravel(), minlength=total) if len(E) else np.zeros(total, dtype=np.int64)
    other = np.full(total, -1, dtype=np.int64)        # the neighbour of a node with one neighbour
    if len(E):
        other[E[:, 0]], other[E[:, 1]] = E[:, 1], E[:, 0]
    tree = cKDTree(P)
    links = []
    for u in np.flatnonzero(deg <= 1):
        if deg[u] == 1:
            ahead = [P[u] - P[other[u]]]
        elif F is not None and F.shape[1] == 1:
            ahead = [F[u, 0], -F[u, 0]]
        else:
            ahead = [None]
        cand = np.array([v for v in tree.query_ball_point(P[u], reach) if comp[v] != comp[u]], dtype=np.int64)
        if not len(cand):
            continue
        w = P[cand] - P[u]
        dist = np.linalg.norm(w, axis=1)
        for t in ahead:
            ok = np.ones(len(cand), dtype=bool) if t is None else \
                (w @ t) / (dist * np.linalg.norm(t) + 1e-300) > cos_min
            if ok.any():
                links.append((u, cand[ok][np.argmin(dist[ok])]))
    return np.array(links, dtype=np.int64).reshape(-1, 2)
