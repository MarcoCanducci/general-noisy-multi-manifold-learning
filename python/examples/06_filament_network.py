"""Connected filaments that thin out towards their ends: what one crawling run misses, and how
repeated crawling (n_runs) and bridging of gaps (bridge) recover it."""
import matplotlib.pyplot as plt
import numpy as np
from scipy.spatial import cKDTree

from manydream import MultiManifoldLearner, datasets

r = 0.1
data = datasets.make_filament_network(random_state=0)
on_filament = data.label > 0
print(f"{len(data.X)} points, {on_filament.sum()} on {len(data.names) - 1} filaments")

settings = [dict(n_runs=1, bridge=0.0), dict(n_runs=10, bridge=0.0), dict(n_runs=10, bridge=2.0)]
fig, axes = plt.subplots(1, len(settings), figsize=(7 * len(settings), 7))
for ax, kw in zip(axes, settings):
    learner = MultiManifoldLearner(r=r, dims=[1], random_state=0, **kw).fit(data.X)
    graphs = learner.graphs_[1]
    nodes = np.vstack([g.nodes for g in graphs])
    recovered = (cKDTree(nodes).query(data.X[on_filament])[0] < r).mean()
    print(f"{kw}: {len(graphs)} graphs, {recovered:.0%} of the filament points within r of a graph, "
          f"{(learner.labels_[on_filament] >= 0).mean():.0%} assigned to a filament")
    ax.scatter(*data.X[on_filament, :2].T, s=1, c="#c8c8c8")
    for k, g in enumerate(graphs):
        for a, b in g.edges:
            ax.plot(*np.c_[g.nodes[a], g.nodes[b]][:2], lw=2, c=f"C{k % 10}")
    ax.set_title(f"n_runs = {kw['n_runs']}, bridge = {kw['bridge']:g}: {recovered:.0%} recovered")
    ax.set_aspect("equal")
fig.savefig("filament_network.png", dpi=120, bbox_inches="tight")
