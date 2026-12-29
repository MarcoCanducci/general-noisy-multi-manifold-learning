import numpy as np
import pytest
from scipy.sparse import csgraph

import manydream
from manydream import datasets
from manydream.crawling import crawl, multi_manifold_crawl


def covered(graph, X, r):
    return manydream._core.KDTree(X).radius_union(graph.nodes, r).astype(bool).mean()


def test_circle_is_a_closed_chain(rng):
    X = datasets.circle(3000, 1.0, 3, rng)
    g = crawl(X, 0.2, 1, seed=0)
    assert g.n_edges == g.n_nodes and (g.degree == 2).all()
    assert csgraph.connected_components(g.adjacency())[0] == 1
    assert np.allclose(np.linalg.norm(g.nodes, axis=1), 1.0)
    assert 0.05 < g.edge_lengths.min() and g.edge_lengths.max() <= 0.2
    assert g.frames.shape == (g.n_nodes, 1, 3)
    # tangent frames are unit vectors orthogonal to the radius
    assert np.allclose(np.linalg.norm(g.frames[:, 0], axis=1), 1)
    assert np.abs(np.einsum("ij,ij->i", g.frames[:, 0], g.nodes)).max() < 0.15


@pytest.mark.parametrize("name,r", [("torus", 0.1), ("mobius", 0.12)])
def test_surfaces_respect_degree_cap_and_cover_the_manifold(rng, name, r):
    X = datasets.torus(30000, random_state=rng) if name == "torus" else datasets.mobius(30000, rng)
    g = crawl(X, r, 2, seed=5)
    assert g.degree.max() <= 4 and g.degree.min() >= 1
    assert csgraph.connected_components(g.adjacency())[0] == 1
    assert covered(g, X, r) > 0.995
    assert len({tuple(sorted(e)) for e in g.edges.tolist()}) == g.n_edges
    assert (g.edges[:, 0] != g.edges[:, 1]).all()
    assert g.edge_lengths.max() <= r + 1e-12
    # frames are orthonormal and tangent: project the normal of the fitted plane
    F = g.frames
    assert np.allclose(np.einsum("kad,kbd->kab", F, F), np.eye(2), atol=1e-8)
    # no two nodes closer than beta * r
    D = np.linalg.norm(g.nodes[:, None] - g.nodes[None], axis=2) + 10 * np.eye(g.n_nodes)
    assert D.min() > 0.4 * r


def test_three_torus_in_4d_is_one_3d_manifold():
    X = datasets.torus3(grid=26)
    g = crawl(X, 1.1, 3, seed=0)
    assert g.dim == 3 and g.degree.max() <= 6
    assert covered(g, X, 1.1) > 0.99
    assert csgraph.connected_components(g.adjacency())[0] == 1


def test_multi_manifold_crawl_separates_interlocked_toroids():
    ds = datasets.make_three_toroids(scale=0.6, random_state=3)
    res = manydream.preprocess.resolve("saf").fit_transform(ds.X, 0.1)
    idx = manydream.dimensionality_index(res.diffused, 0.1).index
    sel = idx == 2
    lab = ds.label[res.indices][sel]
    a = multi_manifold_crawl(res.diffused[sel], 0.1, 2, noisy=res.noisy[sel], random_state=0)
    assert len(a) == 3
    seen = set()
    for g in a:
        counts = np.bincount(lab[g.points], minlength=4)[1:]
        assert counts.max() / counts.sum() > 0.99
        seen.add(int(counts.argmax()))
        assert g.degree.max() <= 4
    assert seen == {0, 1, 2}
    b = multi_manifold_crawl(res.diffused[sel], 0.1, 2, noisy=res.noisy[sel], random_state=0)
    assert all(np.array_equal(x.nodes, y.nodes) and np.array_equal(x.edges, y.edges) for x, y in zip(a, b))
    # the faster epsilon-graph alternative finds the same three structures (possibly fragmented)
    e = manydream.epsilon_graph(res.diffused[sel], 0.1, 2, noisy=res.noisy[sel], random_state=0)
    big = [g for g in e if g.n_nodes > 100]
    assert len(big) >= 3
    for g in big:
        counts = np.bincount(lab[g.points], minlength=4)[1:]
        assert counts.max() / counts.sum() > 0.99


def test_crawling_terminates_on_noise_and_bad_input(rng):
    X = rng.uniform(size=(3000, 3))
    gs = multi_manifold_crawl(X, 0.02, 1, random_state=0)   # hardly any neighbours: nothing to find
    assert isinstance(gs, list) and len(gs) == 0
    gs = multi_manifold_crawl(X, 0.2, 2, random_state=0)
    assert all(g.degree.max() <= 4 for g in gs)
    with pytest.raises(ValueError):
        crawl(X, 0.1, 4)
    with pytest.raises(ValueError):
        crawl(X, -1.0, 1)
    with pytest.raises(ValueError):
        crawl(X, 0.1, 1, eta=0.3, beta=0.5)


def test_graph_helpers(rng):
    X = datasets.circle(2000, 1.0, 2, rng)
    g = crawl(X, 0.2, 1, seed=0)
    two = manydream.ManifoldGraph(np.vstack([g.nodes, g.nodes + 5]), np.vstack([g.edges, g.edges + g.n_nodes]), 1)
    parts = two.components()
    assert len(parts) == 2 and all(p.n_nodes == g.n_nodes and p.n_edges == g.n_edges for p in parts)
    assert np.isclose(g.total_length(), g.edge_lengths.sum())
    assert abs(g.total_length() - 2 * np.pi) < 0.2


def _recovered(graphs, data, r):
    from scipy.spatial import cKDTree
    on = data.X[data.label > 0]
    nodes = np.vstack([g.nodes for g in graphs]) if graphs else np.full((1, 3), 1e9)
    return (cKDTree(nodes).query(on)[0] < r).mean()


def test_aggregate_graphs_merges_overlap_and_branches():
    from manydream.crawling import ManifoldGraph, aggregate_graphs
    line = lambda a, b, n: np.linspace(a, b, n)                                    # noqa: E731
    chain = lambda n: np.c_[np.arange(n - 1), np.arange(1, n)]                     # noqa: E731
    a = ManifoldGraph(line([0, 0, 0], [2, 0, 0], 21), chain(21), 1)                 # spacing 0.1
    b = ManifoldGraph(line([1.52, 0.01, 0], [3.52, 0.01, 0], 21), chain(21), 1)     # overlaps the end of a
    c = ManifoldGraph(line([1.0, 0.02, 0], [1.0, 1.0, 0], 11), chain(11), 1)        # branches off the middle of a
    far = ManifoldGraph(line([0, 5, 0], [0.2, 5, 0], 3), chain(3), 1)               # separate and short
    out = aggregate_graphs([far, c, b, a], 0.1, min_nodes=4)
    assert len(out) == 1
    g = out[0]
    assert g.n_edges == g.n_nodes - 1 and g.degree.max() == 3                      # one tree with one junction
    assert g.edge_lengths.max() < 0.2
    assert np.ptp(g.nodes[:, 0]) > 3.4 and np.ptp(g.nodes[:, 1]) > 0.9
    assert 21 + 10 + 14 <= g.n_nodes <= 21 + 11 + 17                               # repeated nodes are not doubled
    assert len(aggregate_graphs([a, a, a], 0.1)) == 1 and aggregate_graphs([a, a], 0.1)[0].n_nodes == 21
    assert len(aggregate_graphs([far, a], 0.1, min_nodes=1)) == 2
    # a gap of 0.3 ahead of the end of a is bridged; a piece running beside it is not; one arriving at it is
    ahead = ManifoldGraph(line([2.3, 0, 0], [2.6, 0, 0], 4), chain(4), 1)
    side = ManifoldGraph(line([2.0, 0.3, 0], [2.3, 0.3, 0], 4), chain(4), 1)
    arriving = ManifoldGraph(line([1.0, 0.3, 0], [1.0, 0.6, 0], 4), chain(4), 1)
    t = aggregate_graphs([a, arriving], 0.1, bridge=0.35)
    assert len(t) == 1 and t[0].degree.max() == 3
    assert len(aggregate_graphs([a, ahead], 0.1)) == 2
    j = aggregate_graphs([a, ahead], 0.1, bridge=0.35)
    assert len(j) == 1 and j[0].n_nodes == 25 and j[0].meta["n_bridges"] == 1
    assert len(aggregate_graphs([a, ahead], 0.1, bridge=0.25)) == 2
    assert len(aggregate_graphs([a, side], 0.1, bridge=0.35)) == 2


def test_repeated_crawling_and_bridging_recover_a_sparse_filament_network():
    import manydream
    data = manydream.datasets.make_filament_network(random_state=0)
    assert (data.label > 0).sum() > 1500 and len(data.names) > 10
    r, rec = 0.1, {}
    for key, kw in {"one": {}, "ten": dict(n_runs=10), "bridged": dict(n_runs=10, bridge=2.0)}.items():
        res = []
        for seed in (0, 1):
            L = manydream.MultiManifoldLearner(r=r, dims=[1], random_state=seed, **kw).set_data(data.X).run("graphs")
            res.append(_recovered(L.graphs_[1], data, r))
        rec[key] = res
    assert max(rec["one"]) < 0.9                                    # the example is hard for a single run
    assert min(rec["ten"]) >= max(rec["one"]) - 1e-9                # repeating never recovers less than the best single run
    assert abs(rec["ten"][0] - rec["ten"][1]) <= abs(rec["one"][0] - rec["one"][1]) + 0.05
    assert min(rec["bridged"]) > 0.9
    L.run("agtm")                                                   # AGTM is fitted on the merged graphs
    assert (L.labels_[data.label > 0] >= 0).mean() > 0.8 and (L.labels_[data.label == 0] >= 0).mean() < 0.05
    # the defaults are the single run: same graphs as before
    D = L.preprocess_.diffused[L.dim_result_.index == 1]
    g1 = multi_manifold_crawl(D, r, 1, random_state=3)
    g2 = multi_manifold_crawl(D, r, 1, random_state=3, n_runs=1, bridge=0.0)
    assert [g.n_nodes for g in g1] == [g.n_nodes for g in g2] and all(np.array_equal(a.nodes, b.nodes) for a, b in zip(g1, g2))
    with pytest.raises(ValueError):
        multi_manifold_crawl(D, r, 1, n_runs=0)


def test_default_minimum_is_2j_plus_2_and_empty_graphs_are_kept():
    import manydream
    from manydream.datasets import noisy_sample
    rng = np.random.default_rng(1)
    t = np.linspace(0, 1, 400)[:, None]
    D = np.c_[rng.uniform(0, 0.42, 400), rng.normal(0, 0.005, (400, 2))]         # room for 5 to 7 nodes at r = 0.1
    assert len(multi_manifold_crawl(D, 0.1, 1, random_state=0)) == 1             # kept with the default of 4
    assert len(multi_manifold_crawl(D, 0.1, 1, min_nodes=8, random_state=0)) == 0
    # a graph whose nodes have no noisy point of their dimension within the radius: kept unless asked otherwise
    line = noisy_sample(np.c_[2 * t, 0 * t, 0 * t], 0.03, 2e5, rng)

    class Shift:                                                                 # a "diffusion" that moves everything far
        def apply(self, res, r):
            from manydream.preprocess import PreprocessResult
            return PreprocessResult(res.indices, res.noisy, res.diffused + np.array([0.0, 0.5, 0.0]), {})

    for drop, n in ((False, 1), (True, 0)):
        L = manydream.MultiManifoldLearner(r=0.1, dims=[1], preprocess=Shift(), drop_empty_graphs=drop, random_state=0)
        L.set_data(line).run("graphs")
        assert L.n_empty_graphs_ >= 1 and (len(L.graphs_[1]) >= 1) == bool(n)
    L = manydream.MultiManifoldLearner(r=0.1, dims=[1], preprocess=Shift(), random_state=0).fit(line)
    assert all(m.agtm is None for m in L.manifolds_) and (L.labels_ == -1).all()
    from manydream import results
    assert len(results.point_status(L)) == len(line)
