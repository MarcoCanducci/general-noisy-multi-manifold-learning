import warnings

import numpy as np
import pytest

pn = pytest.importorskip("panel")
pytest.importorskip("plotly")

from manydream.gui.app import BALL, App, suggest_radius  # noqa: E402
from manydream.gui.scene import Scene, render  # noqa: E402


@pytest.fixture(scope="module")
def app():
    pn.extension("plotly")
    a = App()
    a.w_example.value = "Three filaments (3-D)"
    a._load_example()
    return a


def test_walk_through_all_steps(app):
    a = app
    assert a._done() == 2 and a.learner.stale_stages == ("preprocess", "dimension", "graphs", "agtm")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        for step in (2, 3, 4, 5):
            a._run_step_impl(step)
            assert a._done() == step + 1 and a.alert.alert_type in ("success", "warning")
    assert len(a.learner.manifolds_) >= 3
    a.w_layers.value = ["Raw data", "Kept points (noisy)", "Diffused points", "Dimensionality index", "Graphs",
                        "Attached points", "AGTM (fitted graph)", "Ball of the radius"]
    a.w_manifold.value = 0
    a.w_quantity.value = "x3"
    a._explore()
    assert a.fig_explore.object is not None
    a.w_pca.value = True
    a.refresh_view()


def test_changing_a_parameter_marks_later_steps_stale(app):
    a = app
    a.w_beta.value = 0.3
    a._sync_params()
    assert a.learner.stale_stages == ("graphs", "agtm") and a._done() == 4
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        a._run_step_impl(5)
    assert a.learner.stale_stages == ()


def test_exports_and_generated_script_reproduce_the_session(app, tmp_path):
    a = app
    assert len(a._dl_model().getvalue()) > 1000 and a._dl_summary().getvalue()[:4] == b"\x89PNG"
    rows = a._dl_labels().getvalue().decode().splitlines()
    assert rows[0].startswith("row,kept,dim_index,manifold") and len(rows) == len(a.X) + 1
    assert rows[0].endswith(",status") and {r.rsplit(",", 1)[1] for r in rows[1:]} <= set("012345")
    assert "Where the points ended" in a.loss_info.object and "in a structure" in a.loss_info.object
    assert a.w_drop_empty.value is False and a._params()["drop_empty_graphs"] is False and "drop_empty_graphs=False" in a.script()
    a.w_layers.value = ["Where points were lost"]
    a.refresh_view()
    diff = a._dl_diffused().getvalue().decode().splitlines()
    assert diff[0].startswith("row,dim_index,manifold,") and diff[0].endswith("_diffused")
    assert len(diff) == len(a.learner.preprocess_.indices) + 1 and "Diffused points (CSV)" in a.w_out_what.options
    ns: dict = {}
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        exec(compile(a.script(), "session.py", "exec"), ns)  # noqa: S102 - our own generated script
    L = ns["learner"]
    assert [(m.dim, m.graph.n_nodes) for m in L.manifolds_] == [(m.dim, m.graph.n_nodes) for m in a.learner.manifolds_]


def test_errors_are_reported_in_the_page(app, tmp_path):
    a = App()
    a._guard(a._run_step_impl, 2)
    assert a.alert.alert_type == "danger" and "load a data set" in a.alert.object
    a.w_path.value = str(tmp_path / "missing.csv")
    a._guard(a._load_path)
    assert a.alert.alert_type == "danger"
    f = tmp_path / "t.csv"
    rng = np.random.default_rng(0)
    T = rng.normal(size=(300, 5))
    T[3, 2] = np.nan
    np.savetxt(f, T, delimiter=",", header="a,b,c,d,e", comments="")
    a.w_path.value = str(f)
    a._guard(a._load_path)
    assert a.alert.alert_type == "success" and a.table.shape == (299, 5) and a.feature_names == ["a", "b", "c"]
    a.w_features.value = ["a"]
    a._guard(a._apply_features)
    assert a.alert.alert_type == "danger"
    a.w_features.value = ["a", "b", "d", "e"]
    a.w_standardise.value = True
    a._guard(a._apply_features)
    assert a.X.shape == (299, 4) and np.allclose(a.X.std(0), 1)


def test_scene_and_radius_helpers(rng):
    X = rng.uniform(size=(5000, 3))
    r = suggest_radius(X)
    import manydream
    assert 20 <= np.median(manydream._core.KDTree(X).radius_count(X[:500], r)) <= 45
    sc = Scene().points("p", X[:100]).points("q", X[:50, :2], np.zeros((50, 3), np.uint8)).lines(
        "l", X[:10], [[0, 1], [1, 2]]).sphere("s", X[0], 0.1)
    assert [l[0] for l in sc.layers] == ["points", "points", "lines", "lines"]
    pane, used = render(sc, "plotly")
    assert used == "plotly" and len(pane.object.data) == 4


def test_laat_mbms_thinned_index_and_viewer_export():
    a = App()
    a.w_example.value = "Three filaments (3-D)"
    a._load_example()
    a.w_filt.value, a.w_diff.value = "laat", "mbms"
    assert a.w_la_ants.visible and a.w_mb_dim.visible and not a.w_saf_h.visible and not a.w_f_min.visible
    a.w_idx_thin.value, a.w_smooth.value = True, 2.0
    assert a.w_idx_rad.visible
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        for step in (2, 3, 4, 5):
            a._run_step_impl(step)
    L = a.learner
    assert [n for n, _ in L.preprocess_.info["steps"]] == ["LAAT", "MBMS"] and a.fig_pre.object is not None
    assert hasattr(L, "index_source_") and len(L.manifolds_) >= 1
    script = a.script()
    assert "LAAT(" in script and "MBMS(" in script and "DensityThin(" in script and "index_preprocess=index_preprocess" in script
    ns: dict = {}
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        exec(compile(script, "session.py", "exec"), ns)  # noqa: S102 - our own generated script
    assert [(m.dim, m.graph.n_nodes) for m in ns["learner"].manifolds_] == [(m.dim, m.graph.n_nodes) for m in L.manifolds_]
    html = a._dl_viewer().getvalue().decode()
    assert html.startswith("<!doctype html>") and "Topology (all structures)" in html and "GUI session" in html


def test_filament_views_in_the_explore_step(app):
    a = app
    k = next(i for i, m in enumerate(a.learner.manifolds_) if m.dim == 1 and m.agtm is not None)
    a.w_manifold.value = k
    a._explore()
    assert a.sv_box.visible and a.w_sv_vals.value and a.w_sv_fvals.value
    # both views are drawn as soon as the filament is selected, each with its own quantities
    assert a.fig_sv_prof.object is not None and a._sv_frames is not None and a.fig_sv_frame.object is not None
    assert set(a._sv_frames["maps"]) - {"density"} == set(a.w_sv_fvals.value)
    before = a.fig_sv_prof.object
    a.w_sv_fvals.value = [a.columns[0]]                    # changing the quantities of one view redraws that view only
    assert set(a._sv_frames["maps"]) - {"density"} == {a.columns[0]} and a.fig_sv_prof.object is before
    a.w_sv_vals.value = [a.columns[1]]
    assert a.fig_sv_prof.object is not before
    a.w_sv_auto.value = False                              # without the box, the buttons decide
    frames = a._sv_frames
    a.w_sv_fvals.value = [a.columns[2]]
    assert a._sv_frames is frames
    a.w_sv_auto.value = True
    a._sv_profile()
    assert a.fig_sv_prof.object is not None
    a.w_sv_up.value = 1
    a._sv_compute_frames()
    assert a.w_sv_frame.visible and a.w_sv_frame.end == len(a._sv_frames["centers"]) - 1 and a.fig_sv_frame.object is not None
    a.w_sv_frame.value = 0
    a._sv_show_frame()
    a.w_manifold.value = -1
    a._explore()
    assert not a.sv_box.visible and a._sv_frames is None
    a._guard(a._sv_profile)
    assert a.alert.alert_type == "danger"


def test_skeleton_and_membership_downloads(app):
    import io
    import zipfile

    z = zipfile.ZipFile(io.BytesIO(app._dl_skeleton().getvalue()))
    assert sorted(z.namelist()) == ["skeleton_edges.csv", "skeleton_nodes.csv"]
    rows = app._dl_membership().getvalue().decode().splitlines()
    assert rows[0].startswith("row,structure,p_on_structure,p_background,p_structure_0") and len(rows) == len(app.X) + 1
    app.w_member.value = "compact"                                      # the layout for many structures
    rows = app._dl_membership().getvalue().decode().splitlines()
    assert rows[0].startswith("row,structure,p_on_structure,p_background,log_density,p_other,structure_1,p_1") and len(rows) == len(app.X) + 1
    app.w_member_top.value = 1
    assert "structure_2" not in app._dl_membership().getvalue().decode().splitlines()[0] and "keeps the 1 most" in app.member_note.object
    app.w_member_top.value = 3
    assert "compact" in app.member_note.object and "full table would be" in app.member_note.object and not app.large_note.visible
    app.w_member.value = "auto"
    assert "the full table" in app.member_note.object and app.w_member_top.disabled


def test_filter_preview_threshold_radii_and_ball():
    a = App()
    a.w_example.value = "Three filaments (3-D)"
    a._load_example()
    r = a.learner.r
    assert np.isclose(a.w_f_rad.value, 0.5 * r) and np.isclose(a.w_mb_rad.value, 0.7 * r) and np.isclose(a.w_idx_r.value, r)
    a.tabs.active = 2
    # density filter: it works on the diffused points, so the diffusion is the first sub-step
    assert a.pre_tabs._names == ["3a. Diffusion", "3b. Filter"] and a.b_diffuse.visible and not a.b_pre.visible
    a._diffuse_then_filter()
    assert a.pre_tabs.active == 1 and a._scores["points"] is a._diffused[1].diffused
    assert a._preview and a.fig_pre.object is not None
    assert a._ball_now() == (a.w_f_rad.value, "filter radius")           # the ball has the radius of the open sub-step ...
    assert "Ball of the radius" not in a.w_layers.value                   # ... and is never switched on by the program
    a.pre_tabs.active = 0
    assert a._ball_now() == (a.w_saf_h.value, "SAF kernel scale")
    a.pre_tabs.active = 1
    a.w_f_min.value = 12
    a._on_threshold()
    kept = int(a._threshold()[1].sum())
    assert f"{kept:,}" in a.filter_info.object
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        a._run_step_impl(2)
    assert len(a.learner.preprocess_) == kept and not a._preview
    assert [n for n, _ in a.learner.preprocess_.info["steps"]] == ["SAF", "DensityFilter"]      # the paper's order
    a.w_f_mode.value = "core+border"
    border = int(a._threshold()[1].sum())
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        a._run_step_impl(2)
    assert border > kept and len(a.learner.preprocess_) == border
    a.w_f_mode.value = "core"
    # LAAT: automatic threshold until the scores are computed, then the slider decides
    a.w_filt.value, a.w_diff.value = "laat", "mbms"
    assert a.pre_tabs._names == ["3a. Filter", "3b. Diffusion"] and a.b_pre.visible and not a.b_diffuse.visible
    assert a._scores is None and a._filter_step()[0][1]["threshold"] == "otsu"
    a._filter_scores()
    auto = int(a._threshold()[1].sum())
    v, (thr, keep) = a._scores["values"], a._threshold()
    a.w_la_thr.value = float(np.round(np.log10(np.median(v[keep]) / a._scores["mean"]), 2))   # half of the kept points
    a._on_threshold()
    kept = int(a._threshold()[1].sum())
    assert 0 < kept < auto and isinstance(a._filter_step()[0][1]["threshold"], float)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        a._run_step_impl(2)
    assert len(a.learner.preprocess_) == kept
    # a radius of its own for the dimensionality index; moving a radius never switches the ball on
    a.tabs.active = 3
    a.w_idx_r.value = 0.8 * r
    a._on_radius("w_idx_r")
    assert "Ball of the radius" not in a.w_layers.value
    assert a._ball_now() == (a.w_idx_r.value, "radius of the dimensionality index")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        a._run_step_impl(3)
    assert np.isclose(a.learner.index_radius, 0.8 * r) and "index_radius=" in a.script()
    # ticked by the user, the ball is one more layer: the others stay, and it follows the open step
    a.w_layers.value = ["Raw data", "Diffused points", "Ball of the radius"]
    names = [t.name for t in a._pane.object.data]
    assert names[:2] == ["raw data", "diffused points"] and names[-1].startswith("radius of the dimensionality index")
    a.tabs.active = 1
    a._on_tab()
    assert [t.name for t in a._pane.object.data][-1].startswith("scale r")
    a.w_layers.value = ["Raw data"]
    a.w_r.value = 1.2 * r                                  # a new scale resets the radii and the scores
    assert np.isclose(a.w_idx_r.value, 1.2 * r) and a._scores is None
    assert "Ball of the radius" not in a.w_layers.value


def test_radii_of_graphs_and_density_models_and_ball_placement(app):
    a = app
    r = a.learner.r
    a.w_idx_r.value = 0.9 * r                              # the later steps follow the radius of the index ...
    assert np.isclose(a.w_gr_r.value, 0.9 * r) and np.isclose(a.w_ag_r.value, 0.9 * r)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        a._run_step_impl(5)
    L = a.learner
    assert np.isclose(L.radius_of("graphs"), 0.9 * r) and np.isclose(L.radius_of("agtm"), 0.9 * r) and "radii" in L.summary()
    n0 = sum(m.n_points for m in L.manifolds_)
    a.w_ag_r.value = 0.45 * r                              # ... until they are given their own
    a._sync_params()
    assert L.stale_stages == ("agtm",)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        a._run_step_impl(5)
    assert sum(m.n_points for m in L.manifolds_) < n0 and "agtm_radius=" in a.script() and "graph_radius=" in a.script()
    a.w_gr_r.value = 1.1 * r
    a._sync_params()
    assert L.stale_stages == ("graphs", "agtm")
    a.tabs.active = 4
    assert a._ball_now() == (a.w_gr_r.value, "radius of the graphs")
    # the ball sits at the centre of the view from the moment its layer is ticked: a radius resizes it in place
    from manydream.gui.scene import Scene, to_xyz
    V = to_xyz(a._view()(a.X))
    a.w_layers.value = a.w_layers.value + [BALL]
    at = a._ball_at[a._frame].copy()
    assert np.allclose(at, 0.5 * (V.min(0) + V.max(0)))
    a.w_gr_r.value = 1.4 * r
    assert np.allclose(a._ball_at[a._frame], at)
    a._cams[a._frame] = {"eye": {"x": 1, "y": 1, "z": 1}, "center": {"x": 0.2, "y": 0.0, "z": 0.0}}   # the user moved the view
    a.refresh_view()
    assert np.allclose(a._ball_at[a._frame], at)                         # placed once: it does not follow
    a.w_layers.value = [x for x in a.w_layers.value if x != BALL]
    a.w_layers.value = a.w_layers.value + [BALL]                         # ticked again: at the centre of the view now
    assert a._ball_at[a._frame][0] > at[0] and np.allclose(a._ball_at[a._frame][1:], at[1:])
    sc = Scene(bounds=(V.min(0), V.max(0)))
    assert np.allclose(sc.extent()[0], V.min(0))
    a._reset_view()
    assert np.allclose(a._ball_at[a._frame], at) and not a._cams
    a.w_layers.value = [x for x in a.w_layers.value if x != BALL]
    a.w_gr_r.value = 1.1 * r
    a.w_idx_r.value = r
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        a._run_step_impl(5)


def test_file_window(tmp_path):
    a = App()
    (tmp_path / "sub").mkdir()
    np.savetxt(tmp_path / "sub" / "t.csv", np.random.default_rng(0).random((40, 3)), delimiter=",", header="a,b,c", comments="")
    (tmp_path / "notes.md").write_text("not a table")
    a.w_path.value = ""
    a.fb_dir.value = str(tmp_path)
    a._fb_start()
    assert a.fb_window.open and list(a._fb_entries) == ["[folder]  sub"]          # folders and tables only
    a.fb_list.value = "[folder]  sub"
    assert a.fb_load.disabled and not a.fb_enter.disabled
    a._fb_open()
    assert a.fb_dir.value == str((tmp_path / "sub").resolve()) and len(a._fb_entries) == 1
    a.fb_list.value = next(iter(a._fb_entries))
    assert not a.fb_load.disabled
    a._fb_open()
    assert not a.fb_window.open and a.source == "t.csv" and a.table.shape == (40, 3)


def test_saving_to_a_folder(app, tmp_path):
    a = app
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        a._run_step_impl(5)
    a.w_out.value = str(tmp_path / "out")
    a.w_viewer_max.value = 2000
    a._save_to_folder()
    files = {f.name: f.stat().st_size for f in (tmp_path / "out").iterdir()}
    assert set(files) == {v[0] for v in a.exports.values()} and min(files.values()) > 100
    assert "**Check:**" not in a.save_info.object                    # few structures: the full table, nothing left out
    a.w_member.value, a.w_out_what.value = "compact", ["membership"]
    a._save_to_folder()
    assert "**Check:**" in a.save_info.object and "p_other" in a.save_info.object
    a.w_member.value, a.w_out_what.value = "auto", list(a.exports)
    small = files["manydream_viewer.html"]
    a.w_viewer_max.value = 0
    a.w_out_what.value = ["viewer"]
    a._save_to_folder()
    assert (tmp_path / "out" / "manydream_viewer.html").stat().st_size > small       # all points against a sample
    assert a.alert.alert_type == "success" and "manydream_viewer.html" in a.save_info.object


def test_figures_never_use_a_window_and_are_closed(app):
    import matplotlib
    import matplotlib.pyplot as plt

    assert matplotlib.get_backend().lower() == "agg"        # an interactive backend crashes in the server's threads
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        app._run_step_impl(3)
        before = len(plt.get_fignums())
        for _ in range(3):                                  # going back to a step and running it again
            app._run_step_impl(3)
    assert len(plt.get_fignums()) <= before


def test_view_keeps_camera_proportions_and_projection(app):
    from manydream.gui.scene import _plotly

    a = app
    a.tabs.active = 4
    seen = []
    for layers in (["Diffused points"], ["Graphs"], ["Raw data", "Graphs", "Diffused points"]):
        a.w_layers.value = layers
        sc = a._pane.object.layout.scene
        seen.append((tuple(sc.xaxis.range), sc.aspectmode, tuple(round(sc.aspectratio[k], 9) for k in "xyz")))
    assert len(set(seen)) == 1 and seen[0][1] == "manual"          # the box does not change with the layers shown
    cam = {"eye": {"x": 0.4, "y": -0.9, "z": 0.2}, "center": {"x": 0.1, "y": 0, "z": 0}, "up": {"x": 0, "y": 0, "z": 1}}
    base = a._base_ar[a._frame][0]
    a._pane.relayout_data = {"scene.camera": cam, "scene.aspectratio": {"x": 2 * base, "y": 1, "z": 1}}
    a.w_layers.value = ["Graphs"]
    sc = a._pane.object.layout.scene
    assert sc.camera.eye.y == -0.9 and sc.camera.center.x == 0.1 and sc.camera.projection.type == "perspective"
    assert np.isclose(sc.aspectratio.x, 2 * base)                   # the zoom of a parallel view is kept too
    a.w_perspective.value = False
    assert a._pane.object.layout.scene.camera.projection.type == "orthographic"
    a.w_keep_view.value = False
    sc = a._pane.object.layout.scene
    assert sc.camera.eye.y is None and np.isclose(sc.aspectratio.x, base) and sc.camera.projection.type == "orthographic"
    a.w_keep_view.value, a.w_perspective.value = True, True
    a._reset_view()
    assert not a._cams and not a._zooms and a._pane.object.layout.scene.camera.eye.y is None



def test_filament_network_with_repeated_crawling_and_bridging(tmp_path):
    a = App()
    a.w_example.value = "Filament network, sparse ends (3-D)"
    a._load_example()
    assert a.w_runs.value == 1 and a.w_bridge.value == 0                     # the single run stays the default
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        for step in (2, 3, 4):
            a._run_step_impl(step)
        single = sum(g.n_nodes for gs in a.learner.graphs_.values() for g in gs)
        a.w_runs.value, a.w_bridge.value = 10, 3.0
        for step in (4, 5):
            a._run_step_impl(step)
    L = a.learner
    assert L.n_runs == 10 and L.bridge == 3.0
    assert sum(g.n_nodes for gs in L.graphs_.values() for g in gs) > 1.2 * single
    assert max(int(m.graph.degree.max()) for m in L.manifolds_) >= 3           # a graph with a junction went through AGTM
    assert "n_runs=10, bridge=3.0" in a.script()
    k = next(i for i, m in enumerate(L.manifolds_) if m.dim == 1 and m.agtm is not None)
    a.w_manifold.value = k
    a._explore()                                                               # the explore step copes with a branched filament
    assert len(a._dl_viewer().getvalue()) > 1000
    assert len(a._dl_labels().getvalue().decode().splitlines()) == len(a.X) + 1
