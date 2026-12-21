"""The pipeline in more than three dimensions: structures of known intrinsic dimension, rotated at
random into d dimensions, with noise in every direction and uniform background."""
import warnings

import numpy as np
import pytest

import manydream


def _noise(n, d, sigma, rng):
    u = rng.normal(size=(n, d))
    u /= np.linalg.norm(u, axis=1)[:, None]
    return u * sigma * rng.uniform(size=(n, 1)) ** (1.0 / d)


def _embed(d, parts, seed=0, sigma=0.05, noise_ratio=0.3):
    rng = np.random.default_rng(seed)
    P, lab = [], []
    for k, G in enumerate(parts):
        Y = np.zeros((len(G), d))
        Y[:, :G.shape[1]] = G - G.mean(0)
        Q, _ = np.linalg.qr(rng.normal(size=(d, d)))
        c = np.zeros(d)
        c[k % d] = 7.0 * (k + 1)
        P.append(Y @ Q.T + _noise(len(G), d, sigma, rng) + c)
        lab += [k + 1] * len(G)
    X = np.vstack(P)
    B = rng.uniform(X.min(0) - 0.5, X.max(0) + 0.5, (int(noise_ratio * len(X)), d))
    return np.ascontiguousarray(np.vstack([X, B])), np.r_[lab, np.zeros(len(B), int)]


def _circle(n, rng):
    t = rng.uniform(0, 2 * np.pi, n)
    return np.c_[2 * np.cos(t), 2 * np.sin(t)]


def _recovered(L, lab, k, j):
    m = lab == k
    ml = L.labels_[m]
    a = ml[ml >= 0]
    top = np.bincount(a).argmax()
    return (L.dim_index_[m] == j).mean(), (a == top).sum() / m.sum(), L.manifolds_[top].dim


@pytest.mark.parametrize("d", [2, 4, 7])
def test_curve_and_surface_in_d_dimensions(d):
    rng = np.random.default_rng(1)
    parts = [_circle(2500, rng)]
    if d >= 3:
        parts.append(rng.uniform(0, 4, (9000, 2)))              # a flat square
    X, lab = _embed(d, parts)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        L = manydream.MultiManifoldLearner(r=0.3, random_state=0, agtm_params=dict(max_iter=15)).fit(X)
    for k, j in enumerate([1, 2][:len(parts)], start=1):
        right, held, found = _recovered(L, lab, k, j)
        assert right > 0.9 and held > 0.9 and found == j
    # in the plane a good part of the small bounding box lies within r of the circle
    assert (L.labels_[lab == 0] >= 0).mean() < (0.25 if d == 2 else 0.1)
    assert L.score_samples(X[:50]).shape == (50,) and L.predict_proba(X[:50]).shape[0] == 50
    assert manydream.results.membership(L)["proba"].shape[0] == len(X)


def test_three_dimensional_piece_in_five_dimensions_and_full_dimension():
    rng = np.random.default_rng(2)
    X, lab = _embed(5, [_circle(2000, rng), rng.uniform(0, 3, (16000, 3))])
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        L = manydream.MultiManifoldLearner(r=0.5, random_state=0, agtm_params=dict(max_iter=3)).fit(X)
    right, held, found = _recovered(L, lab, 2, 3)
    assert right > 0.9 and held > 0.9 and found == 3
    # a structure that fills the space is extracted only when its dimension is asked for
    X, lab = _embed(3, [_circle(2000, rng), rng.uniform(0, 3, (20000, 3))], noise_ratio=0.1)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        L = manydream.MultiManifoldLearner(r=0.4, random_state=0, agtm_params=dict(max_iter=3)).fit(X)
        assert max(m.dim for m in L.manifolds_) < 3
        L.refit(dims=[1, 2, 3])
    assert _recovered(L, lab, 2, 3)[2] == 3 and _recovered(L, lab, 2, 3)[1] > 0.9


def test_gui_with_more_than_three_features(tmp_path):
    from manydream.gui.app import App
    rng = np.random.default_rng(3)
    X, lab = _embed(6, [_circle(2000, rng), rng.uniform(0, 4, (7000, 2))])
    names = [f"f{k}" for k in range(6)]
    path = tmp_path / "six.csv"
    np.savetxt(path, np.c_[X, lab], delimiter=",", header=",".join(names + ["truth"]), comments="")
    a = App()
    a.w_path.value = str(path)
    a._load_path()
    assert list(a.w_features.value) == names[:3]                # a new table starts with three columns
    a.w_features.value = names
    a._apply_features()
    assert a.X.shape[1] == 6 and a.w_dims.options == [1, 2, 3, 4, 5, 6] and a.w_dims.value == [1, 2, 3, 4, 5]
    a.w_r.value = 0.3
    a.w_iter.value = 10
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        for step in (2, 3, 4, 5):
            a._run_step_impl(step)
        assert sorted({m.dim for m in a.learner.manifolds_}) == [1, 2]
        a.w_ax[0].value, a.w_ax[2].value = "f5", "f3"            # any three features in the 3-D view
        a.w_layers.value = list(a.w_layers.options)
        a.refresh_view()
        a.w_pca.value = True
        a.refresh_view()
        assert len(a._dl_viewer().getvalue()) > 1000 and len(a._dl_membership().getvalue()) > 1000
        rows = a._dl_labels().getvalue().decode().splitlines()
    assert len(rows) == len(X) + 1 and all(f in a.script() for f in names)
