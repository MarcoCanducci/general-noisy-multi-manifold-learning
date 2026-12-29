import warnings

import numpy as np
import pytest

import manydream
from manydream import results


@pytest.fixture(scope="module")
def fitted():
    d = manydream.datasets.make_filaments(random_state=0)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        L = manydream.MultiManifoldLearner(r=0.1, dims=[1], random_state=0).fit(d.X)
    return d, L


def test_skeleton_lists_every_node_and_edge(fitted, tmp_path):
    d, L = fitted
    sk = results.skeleton(L)
    assert len(sk["nodes"]) == sum(m.graph.n_nodes for m in L.manifolds_)
    assert len(sk["edges"]) == sum(len(m.graph.edges) for m in L.manifolds_) and (sk["edges"]["length"] > 0).all()
    assert np.allclose(np.c_[sk["nodes"]["x1"], sk["nodes"]["x2"], sk["nodes"]["x3"]][:3], L.manifolds_[0].agtm.means_[:3])
    a, b = results.save_skeleton(L, tmp_path / "sk")
    assert a.read_text().startswith("structure,node,dim,x1,x2,x3") and b.read_text().startswith("structure,node_a,node_b,length")


def test_membership_separates_structure_from_background(fitted, tmp_path):
    d, L = fitted
    r = results.membership(L)
    P = r["proba"]
    assert P.shape == (len(d.X), len(L.manifolds_) + 1) and np.allclose(P.sum(1), 1, atol=1e-6)
    assert np.median(r["on_structure"][d.label > 0]) > 0.9 > 0.2 > np.median(r["on_structure"][d.label == 0])
    far = results.membership(L, d.X.max(0)[None] + 0.0)                 # a corner of the box: background
    assert far["structure"][0] == -1
    beyond = results.membership(L, d.X.max(0)[None] + 5.0)              # outside the data altogether
    assert beyond["structure"][0] == -1 and beyond["on_structure"][0] == 0.0
    out = results.save_membership(L, tmp_path / "m.csv")
    assert out.read_text().splitlines()[0].startswith("row,structure,p_on_structure,p_background,p_structure_0")


def test_validate_counts_errors_and_matches_manifolds(fitted):
    d, L = fitted
    rep = results.validate(results.membership(L)["structure"], d.label, d.names)
    det = rep.detection
    assert det["tp"] + det["fn"] == (d.label > 0).sum() and det["fp"] + det["tn"] == (d.label == 0).sum()
    assert det["precision"] > 0.8 and det["recall"] > 0.8
    assert len(rep.manifolds) == 3 and all(m["recall"] > 0.6 for m in rep.manifolds)
    assert "false positives" in str(rep)
    # a hand-made case: one manifold split in two, one noise structure
    truth = np.r_[np.ones(100), np.zeros(50)].astype(int)
    pred = np.r_[np.zeros(60), np.ones(40), np.full(30, 2), np.full(20, -1)].astype(int)
    rep = results.validate(pred, truth)
    assert rep.detection == dict(tp=100, fp=30, fn=0, tn=20, precision=100 / 130, recall=1.0, f1=2 * (100 / 130) / (1 + 100 / 130))
    assert rep.manifolds[0]["pieces"] == 2 and rep.manifolds[0]["recall"] == 0.6 and rep.spurious[0]["structure"] == 2


def test_membership_in_blocks_and_compact_file(fitted, tmp_path):
    d, L = fitted
    full, K = results.membership(L), len(L.manifolds_)
    blocks = list(results.iter_membership(L, block=700))
    assert len(blocks) > 3 and [b["start"] for b in blocks][:3] == [0, 700, 1400]
    assert np.allclose(np.vstack([b["proba"] for b in blocks]), full["proba"], atol=1e-12)
    # every structure is evaluated only where it can reach: same result as evaluating it everywhere
    from manydream.agtm import MultiManifoldModel
    ref = MultiManifoldModel([m.agtm for m in L.manifolds_], weights=[m.n_points for m in L.manifolds_],
                             background=full["background"], bounds=(d.X.min(0), d.X.max(0))).predict_proba(d.X)
    assert np.allclose(full["proba"], ref, atol=1e-9)
    top = list(results.iter_membership(L, top=2))[0]
    assert "proba" not in top and top["top_proba"].shape[1] == min(2, K)
    assert np.allclose(top["top_proba"][:, 0], full["proba"][:len(top["structure"]), :K].max(1))
    wide = np.loadtxt(results.save_membership(L, tmp_path / "w.csv", layout="wide"), delimiter=",", skiprows=1)
    comp = np.genfromtxt(results.save_membership(L, tmp_path / "c.csv", layout="compact"), delimiter=",", names=True)
    assert comp.dtype.names[:7] == ("row", "structure", "p_on_structure", "p_background", "log_density", "p_other", "structure_1")
    one = np.genfromtxt(results.save_membership(L, tmp_path / "c1.csv", layout="compact", top=1), delimiter=",", names=True)
    assert np.allclose(one["p_other"], wide[:, 4:].sum(1) - wide[:, 4:].max(1), atol=1e-5)      # what one structure leaves out
    chk = results.check_compact_membership(tmp_path / "c1.csv", tolerance=1e-3)
    assert chk["top"] == 1 and chk["points"] == len(d.X) and chk["points_above"] == int((one["p_other"] > 1e-3).sum())
    assert results.check_compact_membership(tmp_path / "c.csv")["max_p_other"] <= chk["max_p_other"]
    with pytest.raises(ValueError):
        results.check_compact_membership(tmp_path / "w.csv")
    assert (comp["structure"] == wide[:, 1]).all() and np.allclose(comp["p_background"], wide[:, 3])
    assert np.allclose(comp["p_1"], wide[:, 4:].max(1), atol=1e-6)
    hit = comp["p_1"] > 0
    assert (comp["structure_1"][hit] == wide[hit, 4:].argmax(1)).all() and (comp["structure_1"][~hit] == -1).all()
    assert results.membership_layout(50) == "wide" and results.membership_layout(51) == "compact"
    with pytest.raises(ValueError):
        results.save_membership(L, tmp_path / "x.csv", layout="other")



def test_save_diffused_writes_the_kept_points_at_their_diffused_positions(tmp_path):
    d = manydream.datasets.make_filaments(random_state=0)
    L = manydream.MultiManifoldLearner(r=0.1, dims=[1], random_state=0).set_data(d.X).run("preprocess")
    A = np.loadtxt(results.save_diffused(L, tmp_path / "d.csv"), delimiter=",", skiprows=1)
    assert open(tmp_path / "d.csv").readline().strip() == "row,x1_diffused,x2_diffused,x3_diffused"
    assert np.array_equal(A[:, 0], L.preprocess_.indices) and np.allclose(A[:, 1:], L.preprocess_.diffused)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        L.run("agtm")
    mu, sd = np.array([1.0, 2.0, 3.0]), np.array([2.0, 1.0, 0.5])
    f = results.save_diffused(L, tmp_path / "e.csv", names=["a", "b", "c"], scaling=(mu, sd), block=1000)
    assert open(f).readline().strip() == "row,dim_index,manifold,a_diffused,b_diffused,c_diffused"
    B = np.loadtxt(f, delimiter=",", skiprows=1)
    rows = B[:, 0].astype(int)
    assert len(B) == len(L.preprocess_.indices) and np.array_equal(B[:, 1], L.dim_index_[rows]) and np.array_equal(B[:, 2], L.labels_[rows])
    assert np.allclose(B[:, 3:], L.preprocess_.diffused * sd + mu)
    with pytest.raises(ValueError):
        results.save_diffused(manydream.MultiManifoldLearner(r=0.1), tmp_path / "x.csv")


def test_point_status_says_where_points_were_lost():
    from manydream.datasets import noisy_sample
    rng = np.random.default_rng(0)
    t = np.linspace(0, 1, 600)[:, None]
    thin = noisy_sample(np.c_[2 * t, 0 * t, 0 * t], 0.03, 3e5, rng)             # a normal filament
    thick = noisy_sample(np.c_[2 * t, 0 * t + 2, 0 * t], 0.12, 3e5, rng)        # as thick as r: a volume to the index
    stub = noisy_sample(np.c_[0.3 * t, 0 * t + 4, 0 * t], 0.03, 3e5, rng)       # too short for min_nodes
    bg = rng.uniform([-0.5, -0.5, -0.5], [2.5, 4.5, 0.5], (1500, 3))
    X = np.vstack([thin, thick, stub, bg])
    part = np.r_[np.zeros(len(thin)), np.ones(len(thick)), np.full(len(stub), 2), np.full(len(bg), 3)].astype(int)
    L = manydream.MultiManifoldLearner(r=0.1, min_nodes=8, random_state=0).set_data(X)
    with pytest.raises(ValueError):
        results.point_status(L)
    L.run("graphs")
    s = results.point_status(L)
    assert s.shape == (len(X),) and len(results.STATUS) == 6
    assert (s[part == 0] == 0).mean() > 0.9                                      # in a structure
    assert (s[part == 1] == 3).mean() > 0.8 and (L.dim_index_[part == 1] == 3).mean() > 0.8
    assert (s[part == 2] == 4).mean() > 0.8                                      # grown but too small
    assert (s[part == 3] == 1).mean() > 0.9                                      # removed by the filter
    L.refit(min_nodes=None)                                                      # the default, 4 for filaments
    L.run("graphs")
    assert (results.point_status(L)[part == 2] == 0).mean() > 0.8                # the remedy that the status names
    L.refit(index_radius=0.3)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        L.run("agtm")
    s = results.point_status(L)
    assert (s[part == 1] == 0).mean() > 0.8 and (s[L.labels_ >= 0] == 0).all()   # a larger index radius finds the thick one
