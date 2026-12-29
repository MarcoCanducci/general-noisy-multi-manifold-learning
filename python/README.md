# MANY-DREAM

MANY-DREAM (Python package `manydream`, C++ core) **detects and models noisy manifolds of different
dimensions in a point cloud**: filaments, surfaces and volumes. It extends the 1-DREAM methodology
for one-dimensional structures (Canducci et al., *1-DREAM: 1D Recovery, Extraction and Analysis of
Manifolds in noisy environments*, Astronomy and Computing 41, 2022) to manifolds of any dimension, after

> M. Canducci, P. Tiňo, M. Mastropietro, *Probabilistic modelling of general noisy
> multi-manifold data sets*, Artificial Intelligence 302 (2022) 103579.

It works for any ambient dimension `d` and any intrinsic dimension `j <= d`. The MATLAB code in
the parent folder is the original implementation; this package is a redesign of it, not a
line-by-line translation (see [Differences from the paper and the MATLAB code](#differences-from-the-paper-and-the-matlab-code)).
It is not the 1-DREAM toolbox itself: the filament case uses the same sequence of methods, with LAAT and
MBMS re-implemented here (see [LAAT and MBMS](#laat-and-mbms-the-1-dream-preprocessing)). The package was
called `examm` before version 0.2; models saved under that name still load.

![Pipeline on the paper's mixed-manifold data set](docs/img/summary_d1.png)

## Install

Requirements: Git, Python 3.10 or newer with its development headers, a C++17 compiler and CMake
(on Ubuntu / WSL: `sudo apt install build-essential cmake python3-dev python3-venv`), and an
internet connection for the download and the install. Once installed, everything runs offline.

```bash
git clone --depth 1 --filter=blob:none --sparse https://github.com/MarcoCanducci/general-noisy-multi-manifold-learning.git
```

```bash
cd general-noisy-multi-manifold-learning && git sparse-checkout set python
```

```bash
python3 -m venv venv && source venv/bin/activate && pip install "./python[gui]"
```

```bash
manydream-gui
```

The first two commands download only the Python package (about 90 MB instead of the whole
repository, 1.6 GB). The third creates a virtual environment and installs the package with the GUI;
on Windows, use `python` instead of `python3` and activate with `venv\Scripts\activate` instead of
`source venv/bin/activate`. The last opens the GUI in the browser: choose a built-in example in
step 1 and run the steps in order.

If something goes wrong:

- `Could NOT find Python (missing: Development.Module)` during the install: the Python headers are
  missing; `sudo apt install python3-dev`, then repeat the `pip install`.
- `ensurepip is not available` when creating the environment: `sudo apt install python3-venv`.
- `xdg-open: no method available` (or no window opens) when starting the GUI: the GUI is running,
  but the system has no browser to open, as under WSL or on a remote machine. Leave it running and
  open `http://localhost:5006` yourself: under WSL in the browser of Windows; on a remote machine
  after `ssh -L 5006:localhost:5006 host` from your own computer. `manydream-gui --no-browser`
  starts it without trying to open a browser.
- Stop the GUI with Ctrl+C. Ctrl+Z only suspends it and keeps the port busy; end a suspended one
  with `kill %1`.
- `RuntimeError: main thread is not in main loop` followed by `Tcl_AsyncDelete` and `Aborted`: an older
  version drew its figures with the Tk window backend of matplotlib, which crashes inside the GUI server,
  typically when going back to an earlier step. Update the package; as a stopgap start the GUI with
  `MPLBACKEND=Agg manydream-gui`.

From an existing copy of the repository, `pip install ./python` installs the library alone; add
`[viz]`, `[gui]` or `[all]` for the extras. Prebuilt manylinux wheels are produced by the `wheels`
GitHub workflow and attached to releases; with a wheel no compiler is needed.

Core dependencies are NumPy and SciPy only. Extras: `manydream[viz]` (matplotlib figures),
`manydream[gui]` (browser GUI), `manydream[io]` (HDF5 and FITS tables).

## Quick start

```python
import manydream

learner = manydream.MultiManifoldLearner(r=0.1, random_state=0).fit(X)   # X: (n_points, n_features)
print(learner.summary())

learner.dim_index_        # dimensionality index of every point (0 = removed as noise / undetermined)
learner.manifolds_        # list of manifolds: .dim, .graph, .agtm, .point_indices
learner.labels_           # manifold each point is attached to (-1 = none)
learner.score_samples(X)  # log density under the combined model
learner.predict(X)        # most probable manifold
```

`r`, the **characteristic scale**, is the only required parameter: the radius of the local
neighbourhoods. It is the physical size at which a structure is locally linear, that is, the
scale at which it can be approximated by a flat patch of its own dimension (a segment for a
curve, a piece of plane for a surface). It expresses what you consider one structure in your
data. It has to be larger than the noise across the structures, and small enough that a
neighbourhood does not span their curvature or two separate structures.

Every intermediate result is kept, and changing a parameter recomputes only what depends on it:

```python
learner.refit(beta=0.3)        # graphs and density models are recomputed, preprocessing is reused
learner.set_params(epsilon=2)  # marks only the AGTM stage stale
learner.run()
```

## The stages

Each stage can also be used on its own.

| Stage | Function / class | What it does |
|---|---|---|
| Preprocess | `manydream.SAF`, `manydream.DensityFilter`, `manydream.DensityThin`, `manydream.LAAT`, `manydream.MBMS`, `manydream.Pipeline` | Diffuses points towards the cores of the structures and removes points in sparse regions. `DensityThin` optionally thins over-dense regions first, for data whose density spans orders of magnitude. `LAAT` and `MBMS` are the 1-DREAM alternatives for filtering and diffusion (see below). Returns row-aligned *noisy* and *diffused* point sets. |
| Dimensionality index | `manydream.dimensionality_index` | Local PCA; the normalised spectrum is compared with the ideal spectra on the probability simplex (Fisher metric), then smoothed spatially. |
| Graphs | `manydream.multi_manifold_crawl`, `manydream.crawl`, `manydream.epsilon_graph` | Manifold crawling builds a graph skeleton of every manifold of a given dimension; the epsilon-graph is the faster, less stable alternative of the paper's section 4.3. |
| Density model | `manydream.AGTM`, `manydream.MultiManifoldModel` | Abstract GTM: manifold-aligned Gaussian mixture on each graph, trained by EM; all models combine into one hierarchical mixture. Also gives curvature along graph edges and node-wise means of any per-point quantity. |

```python
pre    = manydream.Pipeline([manydream.SAF(), manydream.DensityFilter()]).fit_transform(X, r)
dim    = manydream.dimensionality_index(pre.diffused, r)
sel    = dim.index == 2
graphs = manydream.multi_manifold_crawl(pre.diffused[sel], r, dim=2, noisy=pre.noisy[sel], random_state=0)
model  = manydream.AGTM(graphs[0]).fit(pre.noisy[sel][graphs[0].points])
model.edge_curvature(); model.score_samples(X); model.node_means(X, some_quantity)
```

### LAAT and MBMS (the 1-DREAM preprocessing)

The filtering and diffusion steps of 1-DREAM can replace the default ones:

```python
pre = manydream.Pipeline([manydream.LAAT(), manydream.MBMS(dim=1)])        # or preprocess="laat+mbms"
learner = manydream.MultiManifoldLearner(r=0.5, preprocess=pre, dims=[1]).fit(X)
learner.preprocess_.info["laat_pheromone_all"]                 # pheromone of every input point
```

| Step | Replaces | What it does | When to prefer it |
|---|---|---|---|
| `manydream.LAAT` | `DensityFilter` | Ants walk between neighbouring points, preferring jumps aligned with the local principal directions and points that already carry pheromone; points that collect little pheromone are removed (Taghribi et al. 2022). | Filaments and other elongated structures in a background that is dense in places: it selects aligned structures, not merely dense ones. |
| `manydream.MBMS` | `SAF` | Moves every point towards the weighted mean of its neighbours, only across the local tangent space of dimension `dim` (Wang & Carreira-Perpinan 2010). | Structures of one known intrinsic dimension (`dim=1` for filaments). `SAF` needs no `dim` and is the better choice for data with manifolds of several dimensions. |

The two can be mixed with the default steps (for example `[LAAT(), SAF()]`), and they work in any
ambient dimension. Points to keep in mind:

- The radius of the ants (`radius_factor * r`, default 0.7 r) should be small enough that background
  points have fewer than `min_neighbours` neighbours; otherwise ants also reinforce chance alignments
  in the background.
- `LAAT(threshold="otsu")` splits the log-pheromone in two groups; pass a number to keep the points
  with more than that multiple of the mean pheromone.
- `MBMS` needs few iterations (default 5). With many, curved structures drift towards their centre
  of curvature.
- Both are vectorised NumPy implementations of the published update rules, written for this
  package. They are not the 1-DREAM C++ code: the pheromone and alignment terms are normalised by
  their largest value in each neighbourhood, and the dynamic neighbourhood radius of that code is
  not included. On 40,000 points in 3-D the two steps together take about 13 s.

#### LAAT as in the paper, and its Markov chain

`manydream.laat_exact` follows the LAAT paper equation by equation (fixed radius, sum normalisation,
Boltzmann jump probabilities). It is meant for studying the method, not for preprocessing large data.
Without reinforcement (`kappa = 1`) the ants form a Markov chain, and its stationary distribution is
computed directly, with no ants:

```python
from manydream.laat_exact import LAATGraph, run

G = LAATGraph(X, r=0.3)                     # norm="max" divides by the largest value instead of the sum
pi = G.stationary(beta=10.0)                # stationary distribution of the chain, one value per point
F = run(G, start="median", kappa=0.8, beta=10.0, n_epochs=30)   # pheromone of the full LAAT
```

`start` chooses where the ants begin (`"uniform"`, `"median"`, `"density"`, `"stationary"`,
`"complement"`, `"inverse"`, `"one_minus_pi"`), and `length=` gives every ant its own number of jumps.
With `norm="sum"`, `beta` is in effect divided by the number of neighbours, so the chain is close to a
random walk in dense neighbourhoods unless `beta` is large; `norm="max"` removes that dependence.

### Plugging in another preprocessing step

Your own denoiser fits in by implementing one method:

```python
from manydream.preprocess import Preprocessor

class MyDenoiser(Preprocessor):
    def apply(self, state, r):
        keep  = ...                       # boolean mask over state.noisy
        moved = ...                       # new positions of the kept points, same shape
        return state.select(keep).with_diffused(moved)

manydream.MultiManifoldLearner(r=0.1, preprocess=[MyDenoiser(), manydream.DensityFilter()]).fit(X)
```

Steps can be registered by name with `manydream.preprocess.register` or through the
`manydream.preprocessors` entry-point group of an installed package.

### Main parameters

| Parameter | Default | Meaning |
|---|---|---|
| `r` | – | Characteristic scale (see above). |
| `SAF(radius_factor, mu, n_iter)` | 0.3, 0.3, 10 | Diffusion kernel scale `h = radius_factor * r`, repulsion weight, iterations. `h` should be close to the noise thickness. |
| `DensityFilter(radius_factor, min_points)` | 0.5, 6 | A point is kept if its ball of radius `radius_factor * r` holds at least `min_points` points in both the noisy and the diffused set. `min_points` must separate background from structure; `manydream.viz.plot_density_counts` shows the histogram to choose it from. |
| `smooth_factor` | 1.0 | Spatial smoothing radius of the dimensionality index, in units of `r`. |
| `eta`, `beta` | 0.75, 0.4 | Crawling step size and merge tolerance, in units of `r`. |
| `min_nodes` | `2 j + 2` | Smaller graphs are discarded (4 nodes for filaments). |
| `drop_empty_graphs` | `False` | Remove graphs with no noisy point of their dimension within the graph radius of their nodes. By default they are kept, without a density model. |
| `n_runs` | 1 | Number of crawling runs. With more than one, crawling is repeated with other random starting orders and graphs that partly overlap are merged ([below](#structure-missed-by-crawling)). |
| `bridge` | 0 | In units of `r`. Above 0, a free end of a graph is joined to the nearest node ahead of it in another piece within this distance, and short pieces are kept until then ([below](#structure-missed-by-crawling)). |
| `epsilon` | 1 | Spacing, in hops, of the AGTM basis-function centres. |
| `agtm_params` | – | Passed to `AGTM`: `max_iter`, `tol`, `zeta_bounds`, `on_degenerate`, ... |

### More than three dimensions

Nothing in the package is tied to three dimensions: every stage, the results, the figures, the
viewer and the GUI take any number of features `d`, and intrinsic dimensions `j` from 1 to `d`.
Checked on curves, surfaces and flat or curved `j`-dimensional pieces rotated at random into `d`
dimensions, with noise in all directions and uniform background:

| `d` | intrinsic dimensions recovered together |
|---|---|
| 2 | 1, and 2 with `dims=[1, 2]` |
| 3 – 10 | 1 and 2 |
| 4, 5, 6, 10 | 3 (flat piece; 3-torus in 6 and 10) |
| 5, 6, 10 | 4 |
| 6 | 5 |

In each case the dimensionality index was right for 93 – 100 % of the points of a structure and one
graph held 93 – 100 % of them. What changes with the dimension is the amount of data and time:

- **Points.** The number of points needed grows with the *intrinsic* dimension: the density filter
  asks for 6 points within `r / 2`, a volume proportional to `(r / 2)^j`. A 3-torus that was found
  with 16 points in that ball was lost entirely with 5. If a structure of high `j` disappears in the
  preprocessing, increase `r` or lower `DensityFilter(min_points=...)`.
- **Degenerate components.** A Gaussian in `d` dimensions needs at least `d + 1` points, so the same
  sampling gives more flagged components as `d` grows: for one torus with 8 points per node, 30 of
  1,240 components in 3-D and 1,103 of 1,221 in 10-D; with 25 points per node, none and 1. The
  flagged components are frozen and the assignment of points stays usable, but their covariances
  are not fitted. Use a larger `epsilon` or `r` (fewer, larger components) or more points.
- **Time.** Preprocessing, index and crawling stay within seconds to tens of seconds. The AGTM fit
  costs nodes × points per iteration, and the number of nodes grows like `(size / (eta r))^j`: about
  10 s for a surface with 1,600 nodes, 6 – 13 min for a 4-D piece with 9,600 nodes and 60,000
  points, 8 min for a 5-D piece with 16,000 nodes (4 cores). `agtm_params=dict(max_iter=...)` and a
  larger `eta` or `epsilon` shorten it.
- **Full dimension.** `dims` defaults to `1 .. d-1`; pass `dims=range(1, d + 1)` (in the GUI, tick the
  highest dimension in the Graphs step) to extract structures that fill the space.
- **GUI.** A loaded table starts with its first three columns as features; select the others in
  step 2. The 3-D view shows three chosen features or principal components, the computations use
  all of them.

### Structure missed by crawling

Crawling can leave out structure that is visibly in the data, for two separate reasons.

1. **The random starting points.** A crawl that starts at an unlucky place stays below `min_nodes`
   and is discarded, and the points it used are not visited again, so what is left of that structure
   may be too short as well. Which parts are lost changes with `random_state`. `n_runs=10` repeats
   the crawling with ten starting orders and merges the result (`crawling.aggregate_graphs`): the
   graphs are taken from the largest to the smallest, nodes closer than `eta * r` to a node already
   accepted are dropped as repetitions, and the new part of a graph is joined to the accepted graph
   where it continues or branches off it. Merged graphs can have junctions; AGTM handles them.
2. **Where a crawl stops.** A step needs `min_points` points within `r` of the new node. Along a
   filament that thins out, one gap ends the crawl, and the stretch behind the gap is often shorter
   than `min_nodes` and is dropped. Lowering `min_nodes` keeps these stretches as separate graphs.
   `bridge=2` keeps them and joins every free end to the nearest node ahead of it (within 45° of the
   direction of arrival) in another piece, up to `2 r` away; `min_nodes` is applied after joining.
   Larger values start to connect structures across empty space, so check the graphs.

`datasets.make_filament_network()` is a test case for both: curved filaments joined in a network,
each fading to a tenth of its density at the ends. With `r = 0.1`, measured over six seeds as the
share of filament points within `r` of a graph node:

| `n_runs` | `bridge` | recovered | between seeds |
|---|---|---|---|
| 1 | 0 | 0.78 – 0.84 | different pieces each time |
| 10 | 0 | 0.84 | the same |
| 1 | 2 | 0.96 | the same |
| 10 | 2 | 0.96 | the same |

These are with the default `min_nodes` of 4; with 8, the single run recovers 0.53 – 0.59.
0.96 is all that survives the preprocessing and the dimensionality index in this example. Both
settings default to the single run of the paper, and both apply to `graph="crawl"` only. See
`examples/06_filament_network.py`.

### Finding out where structure is lost

`results.point_status(learner)` gives, for every point, where it ended (an index into
`results.STATUS`). It needs the graphs stage.

| Status | Meaning | What to change |
|---|---|---|
| 0 in a structure | Attached to a graph that was kept. | – |
| 1 removed by the filter | Not kept by the preprocessing. | The filter threshold or radius. |
| 2 no dimensionality index | Kept, but too few points around it for an index. | A larger index radius. |
| 3 dimension not extracted | Its index is a dimension not in `dims`. | See below. |
| 4 grown but too small | Crawling placed nodes there, in a piece below `min_nodes`. | Lower `min_nodes`, raise `bridge`. |
| 5 not reached by a graph | Right index, but no node was placed near it. | A larger graph radius. |

Status 3 is the usual reason why a dense, clearly visible filament gets no graph. The index judges
the shape of the points within `r`: a filament about as thick as `r` fills that ball like a volume
and gets index 3, so it is never crawled as a curve. With filaments of noise radius 0.03 – 0.07 and
`r = 0.1`, 97 – 100 % of the points ended in a structure; with noise radius 0.1 or 0.15, none did, and
90 – 100 % had index 3. Use a radius of at least about twice the thickness for the index
(`index_radius`), or a diffusion that thins the structures first (`MBMS(dim=1)`, or SAF with a larger
kernel). In the GUI the Graphs step lists the counts per status, the layer *Where points were lost*
shows them in the view, and the per-point results file has them in its last column.

### Hierarchical model and outliers

`manydream.HierarchicalAGTM` organises AGTMs in a tree and trains it top-down with the EM scheme of
Tiňo and Nabney's Hierarchical GTM (IEEE TPAMI 24(5), 2002): the children of a trained model are
fitted on all points, each weighted by the parent's responsibility for it, siblings compete for
points, and every model carries a parent-conditional mixing coefficient. Two optional additions
to the paper: each internal node keeps its own model as a *residual* leaf (points of a structure
that none of its sub-structures explains), and a uniform *background* leaf sits under the root.

```python
H = manydream.build_hierarchy(X, radii=[0.8, 0.4], background=0.01)   # coarse to fine
print(H.summary())
H.score_samples(X)                 # log density (mixture of the leaves)
H.outliers(X, alpha=1e-3)          # below the 0.1 % quantile of what the structures themselves generate
H.outliers(X, alpha=None, percentile=1)   # or: the lowest 1 % of the data
H.background_probability(X); H.residual_probability(X); H.predict(X)
```

**Regional outliers.** The density score above is low wherever the data are sparse. To ask
instead which points lie farthest *off* a structure at a given position on it, use

```python
res = H.regional_deviation(X)      # dict of arrays, one entry per point
res["leaf_name"], res["node"]      # the structure and the position on it (node; plus toward / fraction)
res["distance"]                    # offset in the space orthogonal to the local tangent
res["p_value"]                     # model tail probability of an offset at least this large
res["regional_rank"]               # rank among the points at the same position (within `hops` graph steps)
H.regional_outliers(X, rank=0.99, p_value=1e-3)
```

Every point is assigned to its most probable structure in the global model, placed at the
nearest position on that structure's graph, and its offset is measured across the manifold
only. `AGTM.orthogonal_deviation` does the same for a single model.

`build_hierarchy` detects structures at the first radius on all data, then searches with each
finer radius inside the region of every current leaf. A tree can also be assembled by hand with
`HierarchicalAGTM().set_data(X)` and `add_children(graphs, parent)`. `AGTM.fit` accepts
`sample_weight`.

### Degenerate mixture components

The covariance scale `zeta_i` of each AGTM component is unbounded by default. Every EM iteration
checks each component for too few points (`min_resp`), a collapsing scale (`collapse_ratio`), an
exploding scale (`explode_ratio`) and non-finite values, and the whole model for a decreasing
log-likelihood. `on_degenerate="freeze"` (default) keeps the offending component's scale fixed
and continues, `"stop"` ends training, `"raise"` raises `DegenerateModelError`. Flags, reasons and
the iteration of each event are in `model.diagnostics_`. `zeta_bounds=(lo, hi)` adds a hard clamp.

## Visualisation

`manydream.viz` (matplotlib) has one figure per stage, each returning a `Figure`:

`plot_data`, `plot_preprocess`, `plot_density_counts`, `plot_dim_index`, `plot_simplex`,
`plot_confusion`, `plot_graphs`, `plot_crawl_progress`, `plot_unfolded`, `plot_agtm`,
`plot_loglik`, `plot_curvature`, `plot_node_values`, `plot_summary`, and for one-dimensional
manifolds `plot_filaments`, `plot_profile`, `plot_cross_sections` and `filament_table`.

Data with more than three features are shown with `axes=(i, j, k)` (feature indices) or
`projection="pca"`; computations always use all features.

![Filaments](docs/img/filaments.png)

### Interactive viewer

```python
from manydream.viewer import export_viewer
export_viewer("viewer.html", X, {"run A": H_a, "run B": H_b}, names=feature_names,
              extra={"redshift": z, "class": labels})          # extra is optional
```

writes one self-contained HTML page for one or several fitted hierarchies (no server; plotly.js
is embedded). To make a viewer for new data, fit the hierarchies on it and call `export_viewer`
again; `examples/05_viewer_for_your_data.py` does both from the command line.

- **3-D view**: the points with a choice of the three features, the graphs, a tree for switching
  structures, parents, leaves or residuals on and off, and toggles per dimension.
- **Graph view**: one structure at a time, drawn in its own dimension by unfolding its graph
  (multidimensional scaling of the distances along the edges): a curve as a line with a
  profile above it, a surface in the plane, a 3-D structure in space, a 4-D one through 3-D
  projections of four intrinsic coordinates. Nodes can be coloured by points per node, a score,
  outliers per node, degree, curvature, noise scale, covariance scale, degenerate components or
  the mean of any feature or label; edges by curvature, length or the distortion of the layout;
  node size can follow the number of points.
- **Model density**: iso-surfaces (iso-curves when z is set to "none") of the fitted model
  projected onto the shown features, for the ticked structures together or separately. Each
  surface encloses a chosen share (50, 90, 99, 99.9 %) of the model's probability mass, so
  outliers can be checked against the model they are judged by.
- **Outliers**: on any per-point score (log density, orthogonal distance, its Mahalanobis form
  and tail probability, regional rank, background probability), by percentile or by an explicit
  threshold, over all shown points or within each structure. Selections download as CSV.
- **Extra labels**: per-point values (numbers or categories) for colouring points and nodes,
  passed as `extra=` or loaded later in the page from a CSV (one line per point in the original
  order, or with a `row` column holding the point index). A loaded file stays in the browser.

## Using the results: skeletons, membership, validation

```python
from manydream import results

results.save_skeleton(learner, "run1")            # run1_nodes.csv and run1_edges.csv
m = results.membership(learner)                   # per point: P(each structure), P(background)
clean = X[m["on_structure"] > 0.5]                # noise cleaning
results.save_membership(learner, "run1_membership.csv")

report = results.validate(m["structure"], truth, names)   # truth: 0 = noise, k = k-th manifold
print(report)
```

| Function | What it gives |
|---|---|
| `skeleton`, `save_skeleton` | The nodes and edges of every fitted structure (positions after training, on the mean curve or surface). |
| `point_status`, `STATUS` | For every point, whether it ended in a structure and otherwise the stage at which it was lost. |
| `save_diffused` | The points the preprocessing kept, at their diffused positions, with their row in the data, dimensionality index and structure. |
| `membership`, `save_membership` | For every point, the probability of belonging to each structure or to the uniform background, and the most probable one. |
| `validate` | Against known labels: true and false positives and negatives for noise against structure, with precision and recall; and for each true manifold its best-matching structure, recall, purity and the number of pieces it was split into. |

The GUI's last step offers the skeleton and the membership table as downloads.

**Many points and structures.** The membership table has one cell per point and structure, and
nearly all of them are zero. `membership` returns it in full; for large data use the functions
that never hold it:

```python
results.save_membership(learner, "m.csv")                    # written a block of points at a time
results.save_membership(learner, "m.csv", layout="compact")  # 3 most probable structures per point
for b in results.iter_membership(learner, top=3):            # the same, in memory, block by block
    b["start"], b["structure"], b["on_structure"], b["top_structure"], b["top_proba"]
```

`layout="wide"` has one column per structure; `"compact"` has `structure_1, p_1, ...` for the
most probable structures of every point (-1 and 0 where there are fewer), the log density and
`p_other`, so its size does not depend on the number of structures. The default is wide up to 50
structures and compact above. On 300,000 points with 1,958 filaments the compact file is
21 MB against 1.2 GB for the full table, and writing either takes about 0.2 GB of memory.

**How many structures to keep per point.** The compact file keeps `top` structures per point
(3 by default). A point inside one filament needs one; a point where several structures meet
needs more. The column `p_other` is the probability on the structures that were *not* written,
so the file itself says whether `top` was enough:

```python
results.save_membership(learner, "m.csv", layout="compact", top=3)
print(results.check_compact_membership("m.csv"))
# {'max_p_other': 0.0, 'points_above': 0, 'points': 300000, 'top': 3}   -> nothing was lost
# if 'points_above' is not 0: write it again with a larger top
```

In the GUI (step 7, *Explore & export*):

1. Under *Membership probabilities (CSV)*, set *Layout of the membership file* to *Compact*
   (above 50 structures *Automatic* already chooses it). The line below shows the expected size.
2. Set *Compact: structures kept per point* (3 to start with).
3. At the bottom of the step, tick *Membership probabilities (CSV)*, choose the folder and
   press *Save the ticked items to the folder*. For large data use this rather than the
   download button: the file goes to the disk directly.
4. Read the **Check** line that appears next to the saved file. "Nothing was lost" means the
   number was enough. Otherwise it says how many points have probability on structures that
   were not written: raise the number of step 2 and save again.

**How structures are numbered.** Everywhere (`learner.labels_`, the `manifold` column of the
per-point file, the membership file, the skeletons, the viewer) structure `k` is
`learner.manifolds_[k]`: ordered by dimension first (all 1-D, then 2-D, ...), and within a
dimension from the one with most attached points to the one with fewest. The number says nothing
about position. In the per-point file a point gets the number of a structure if the filter kept
it and it lies within the radius of the density models (`agtm_radius`) of that structure's
graph; if it is that close to several, it gets the one whose model, weighted by its share of
the points, gives it the highest density. All other points get -1. This is a hard assignment
without a background; the membership file is the soft version, for all points, with a
background, so the two can differ for points at the edge of a structure.

Reading the file: `structure` is the most probable structure of the point (-1: background),
`p_on_structure` = 1 - `p_background`, and `p_1 + p_2 + ... + p_other = p_on_structure`.

## Views of one-dimensional manifolds (1-DREAM)

`manydream.streamviz` implements the two visualisation techniques of the 1-DREAM paper (Canducci et al.
2022, section 4) for quantities carried by the points of a filament or stream. Both use the fitted
1-D model (the stream GTM) for the curve and its tangents.

```python
from manydream import streamviz as sv

m = learner.manifolds_[0]                                   # a 1-D manifold
values = {"temperature": T, "density": rho}                 # one value per point of X

prof = sv.bidimensional_profile(m, X, values, r_max=0.5, n_radial=19)
sv.plot_bidimensional_profile(prof)                         # along the manifold x distance from its core

frames = sv.comoving_frames(m, X, values, side=1.0)         # planes perpendicular to a refined spine
sv.plot_comoving_frame(frames, 40, X)                       # one frame
sv.animate_comoving_frames(frames, "stream.mp4", X)         # the movie
```

| View | What it shows | Parameters (paper's symbols) |
|---|---|---|
| Bi-dimensional profile | The mean of each quantity in cylindrical shells around every segment of the curve, as one image: position along the manifold against distance from its core. | `r_max` (r_M), `n_radial` (c) |
| Co-moving orthonormal frames | A plane perpendicular to the curve, with a pair of axes that stays consistent along it, moved along a refined spine; on each plane the quantities, the point density and the density of the fitted model are mapped on a grid. | `side` (a), `n_pixels` (M = 25), `upsample` (N = 5), `depth` (b) |

Means are Gaussian-weighted; the SPH weights of the paper are not implemented. In 3-D the in-plane
axes are those of the paper (eq. 55-56); in other dimensions a basis carried along the curve is used.
With sparse data, increase `half_thickness` so that every plane holds enough points.

## GUI

```bash
pip install "./python[gui]"
manydream-gui                 # or: manydream-gui mydata.csv
```

The GUI opens in the browser and walks through the methodology: **Data → Features → Preprocess →
Dimensionality → Graphs → AGTM → Explore & export**. Each step has its parameters, a run button,
key numbers and a diagnostic figure; the 3-D view shows the layers of all completed steps
together (raw data, kept and diffused points, dimensionality index, graphs, attached points,
fitted models, the scale `r`). Changing a parameter marks the later steps as to be redone. The
last step exports the fitted model, per-point results, the diffused points, a summary figure, a Python script that
reproduces the session, and the standalone interactive viewer (one HTML page with the 3-D data view,
each structure's unfolded graph, all structures together and the outlier criteria).

The steps expose the same choices as the library:

- **Preprocess**, in two sub-steps that follow the order of the method. With the **density filter** the
  diffusion comes first (3a) and the filter second (3b), as in the paper: the filter counts the points in a
  ball among both the raw and the diffused points. With **LAAT** the filter comes first (3a) and the
  diffusion second (3b), as in 1-DREAM. In the filter sub-step the threshold is chosen on the figure:
  moving it shows, in the 3-D view, only the points that would be kept, coloured by their score, with a
  histogram in which the removed part is grey. The pipeline that runs is the same as from the library; the
  two pairs can be mixed.
- **Radii**: the filter, the diffusion, the dimensionality index, the graphs and the density models each have
  their own radius, in the units of the data. The first three start at the usual fractions of the scale `r`
  of step 2 (0.5 r for the density filter, 0.7 r for LAAT and MBMS, 0.3 r for SAF, r for the index) and are
  reset when `r` changes. The radius of the graphs (`graph_radius`) and the radius within which points are
  attached to a graph for its density model (`agtm_radius`) start at the radius of the index and follow it
  until changed. Ticking the layer *Ball of the radius* draws a wire ball with the radius of the open step,
  on top of the other layers, to compare with the structures. It is placed at the centre of the view (the
  point the view turns around) when the layer is ticked and stays there: changing the radius resizes it in
  place, turning the view leaves it where it is on the screen, and zooming enlarges it with the data, since
  it is an object of that radius among the points. To move it, go to another place and tick the layer again.
- **Keeping the view**: after rotating, zooming or moving the 3-D view it stays where it was left when a
  parameter, a layer or a step changes, so one region can be followed through the changes; the axes keep
  the extent of the whole data set. *Reset the view* shows the whole scene again, and unticking *Keep my
  view when something changes* gives the whole scene after every change. Selecting one structure in the
  last step still closes in on that structure. The box of the axes keeps its proportions as well, so the
  perspective does not shift when layers are switched. Unticking *Perspective* gives a parallel projection,
  in which sizes do not depend on the distance.
- **Dimensionality**: the radius of the neighbourhoods (`index_radius`), the smoothing width, estimating
  the index on a thinned copy of the data (`index_preprocess`), and the inverse-density weighting
  (`index_density_weight`). It works on the filtered and diffused points of step 3.
- **Explore**: for a 1-D manifold, the two 1-DREAM views (`manydream.streamviz`): the bi-dimensional profile,
  and the co-moving frames with a slider to walk along the filament and a movie download. Each view has its
  own choice of quantities (columns of the table). Both are drawn as soon as a filament is selected and
  redrawn when their quantities change; a checkbox turns this off, and the buttons redraw after changing
  the other settings. The settings of each view sit directly above its figure, and every setting has a
  "?" that explains it on hovering or clicking.
- **Loading a table**: *Browse for a file…* opens a window that lists the folders and tables of the machine
  that runs the GUI; the path can also be typed, or a small file uploaded through the browser.
- **Many structures**: the legend of the 3-D view is a narrow window beside the plot that scrolls, so
  thousands of filaments do not cover the view.
- **Membership file**: a selector chooses between the full table and the compact layout (see the results
  section); the expected size is shown next to it.
- **Exports and large data**: every download says what its file contains. A download is built in the memory
  of the server and passes through the browser; for large data use *Save the ticked items to the folder*
  in the last step, which writes the files directly to the disk one after the other. The viewer page can
  be limited to a random sample of the points (`export_viewer(..., max_points=...)` from the library); the
  structures are still fitted on all points.

Because it runs in the browser it needs no X server under WSL, and it can be used on a remote
machine through an SSH port forward (`ssh -L 5006:localhost:5006 host`, then `manydream-gui
--no-browser` on the host).

The 3-D view is drawn by Plotly (WebGL in the browser). `manydream-gui --backend pyvista` renders the
view with PyVista on the server instead and shows the image with camera sliders; this needs an
off-screen OpenGL library (`sudo apt install libosmesa6`).

![GUI](docs/img/gui_agtm.png)

## Examples

- `examples/walkthrough.ipynb` – the whole methodology step by step, with figures.
- `examples/01_three_toroids.py`, `02_mixed_manifolds_D1.py`, `03_torus3_in_4d.py`,
  `04_filaments_1d.py`.
- `examples/06_filament_network.py` – connected filaments with sparse ends: a single crawling run
  compared with repeated crawling and bridged gaps.
- `benchmarks/bench.py` – time per stage. On 4 cores: about 20 s for the 105 000-point data set D1
  and 25 s for 315 000 points, most of it in the AGTM fit.

`manydream.datasets` generates the paper's data sets (`make_d1`, `make_three_toroids`, `torus3`, ...)
and `make_filament_network`, a network of filaments with sparse ends.

## Differences from the paper and the MATLAB code

The package follows the paper's methodology; where the paper and the MATLAB code disagree, or
where a different choice is numerically sounder, it deviates. All of these are parameters.

| Topic | Paper | MATLAB | manydream |
|---|---|---|---|
| Ambient / intrinsic dimension | any | 3-D, `j <= 2` (`j <= 3` in an unused variant) | any `d`, any `j <= d` |
| SAF | `h = 0.05`, `mu = 1e-3`, 5 iterations | same scheme, hard-wired to 3-D | same scheme; defaults `h = 0.3 r`, `mu = 0.3`, 10 iterations. With almost no repulsion, surfaces and volumes clump into ridges and are then labelled 1-D; these defaults reproduce the paper's index accuracy on D1. |
| Density filter | both balls sparser than `tau` → removed | count > 5, result depends on the order of the points | order-independent: keep points with `>= min_points` neighbours in both sets (`mode="core+border"` also keeps their neighbours); radius `r / 2` |
| Barycentric coordinates | solved per point | 3-D triangulation | closed form `alpha_j = j (lambda_j − lambda_{j+1})` for any `d` |
| Index smoothing radius | `r` | `2 r` | `smooth_factor * r`, default `r` |
| Too-small neighbourhoods | – | NaN rows silently dropped (misaligning the output) | index 0, output always aligned with the input |
| Tangent frame while crawling | parent eigenvectors projected and normalised | two (or three) stored edge directions | parent frame projected and re-orthonormalised (polar factor), any `j` |
| Node degree | not limited | at most `2 j`, with exceptions | at most `2 j` (one neighbour per ± frame direction) |
| Node identity | – | coordinates printed to strings and parsed back | point indices |
| Minimum graph size | – | `2 j + 2` nodes | `2 j + 2` nodes (`min_nodes`) |
| Basis functions | RBF of graph distance, `gamma = 2 epsilon` | width `3 x` centre spacing, centres only at nodes of degree `> j` | RBF of graph distance, `gamma = 2 epsilon`, **normalised** to sum to one at every node, centres from an epsilon-net over all nodes. Plain RBFs cannot reproduce the node positions of an irregular crawled graph (residual larger than the node spacing); normalised ones can. |
| Local covariance | kernel scale `l_i` (mean embedded edge length) | kernel scale `2 r`, replaced by `0.01 I` if ill-conditioned | paper's `l_i`, relative eigenvalue floor (`cov_floor`) |
| W update | eq. 9 | truncated-SVD pseudo-inverse; precisions rescaled cumulatively across iterations | eq. 9 with consistent precisions, Cholesky or conjugate gradients |
| zeta | eq. 10, unbounded | clamped to [0.1, 2] | eq. 10, unbounded, with degeneracy detection; optional bounds |
| Log-likelihood | – | not guaranteed to increase | monotone (checked every iteration) |
| Curvature | eq. 23 (second difference) | – | eq. 22 (change of unit tangent per arc length, default) or eq. 23 |
| Combined model | hierarchical mixture | manifold weights not normalised by component count | weights proportional to points per manifold; optional uniform background |

Things that are **not** included: the dynamic neighbourhood radius of the 1-DREAM LAAT code.

## Tests

```bash
pip install "./python[test]"
pytest python/tests
```

The suite checks the compiled kernels against brute-force NumPy references, the index on flats of
every dimension, crawling on circles, a torus, a Möbius strip and a 3-torus in 4-D, AGTM
(monotone likelihood, normalised density, curvature of circles equal to the inverse radius,
degeneracy handling) and the full pipeline on the paper's data sets.

## Licence

GNU Affero General Public License v3 or later, as the MATLAB sources.
