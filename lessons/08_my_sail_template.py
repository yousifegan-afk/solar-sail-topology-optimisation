# %% [markdown]
# # Lesson 08 - Your own sail configuration (template)
#
# Copy this file to projects/<name>.py and build anything you can describe
# with masks and load vectors. Below: a "four-petal" sail - a square domain with
# circular cut-outs between the petals, membrane attached at four petal tips
# and at four mid-edge points. Change everything.
#
# Recipe:
#   1. Mesh(nelx, nely)                         - the design domain
#   2. passive_void / passive_solid masks       - mesh.elements(lambda x, y: ...)
#   3. supports: prob.fix(mesh.dofs(nodes))     - nodes from mesh.nodes(lambda x, y: ...)
#   4. load cases: f = prob.new_load(); f[dofs] = ...
#   5. optimize(...), then show(...)

# %%
from _common import OUT
import numpy as np
import matplotlib.pyplot as plt
from sailtopo import Mesh, Problem, optimize, show, show_loads

N = 100
c = N / 2
mesh = Mesh(N, N)
r = lambda x, y: np.hypot(x - c, y - c)

# --- geometry ------------------------------------------------------------- #
hub = mesh.elements(lambda x, y: r(x, y) < 6)
cutouts = np.zeros(mesh.nel, bool)
for ang in np.deg2rad([0, 90, 180, 270]):            # holes on the mid-edges
    hx, hy = c + 0.5 * N * np.cos(ang), c + 0.5 * N * np.sin(ang)
    cutouts |= mesh.elements(lambda x, y: np.hypot(x - hx, y - hy) < 0.22 * N)

# --- supports: clamp the hub ----------------------------------------------- #
prob = Problem(mesh)
prob.fix(mesh.dofs(mesh.nodes(lambda x, y: r(x, y) < 5)))

# --- attachment points: petal tips (corners) ------------------------------- #
tips = np.array([mesh.nodes(lambda x, y: (x == px) & (y == py))[0]
                 for px, py in [(1, 1), (N - 1, 1), (N - 1, N - 1), (1, N - 1)]])
pads = np.zeros(mesh.nel, bool)
for t in tips:
    pads |= mesh.elements(lambda x, y: np.hypot(x - mesh.node_x[t], y - mesh.node_y[t]) < 3)

dx, dy = c - mesh.node_x[tips], c - mesh.node_y[tips]
rr = np.hypot(dx, dy)

f = prob.new_load()                                   # membrane tension
f[2 * tips] = dx / rr; f[2 * tips + 1] = dy / rr
f = prob.new_load()                                   # control torque
f[2 * tips] = -dy / rr; f[2 * tips + 1] = dx / rr

# %%
res = optimize(prob, volfrac=0.15, rmin=2.0, passive_void=cutouts, passive_solid=hub | pads,
               symmetry="c4", maxiter=150, title="my sail")

fig, axs = plt.subplots(1, 2, figsize=(10, 5))
show_loads(mesh, prob, ax=show(mesh, cutouts * 0.15 + (hub | pads), ax=axs[0], title="Setup"))
show(mesh, res.xPhys, ax=axs[1], title=f"c = {res.compliance[-1]:.3g}")
fig.tight_layout()
fig.savefig(OUT / "08_my_sail.png", dpi=150)
plt.show()
