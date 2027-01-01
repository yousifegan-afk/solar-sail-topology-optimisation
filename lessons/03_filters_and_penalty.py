# %% [markdown]
# # Lesson 03 - Why filters exist: checkerboards, mesh dependence, local minima
#
# Raw SIMP is ill-posed: finer meshes keep finding finer microstructures, and Q4
# elements reward artificial "checkerboard" patterns that look stiff numerically.
# Filtering imposes a minimum length scale ~ rmin. Two common choices:
# * sensitivity filter (Sigmund 1997): smooth dc, heuristic but robust
# * density filter (Bruns & Tortorelli 2001, Bourdin 2001): x_phys = H x, consistent
#
# This lesson runs a small parameter sweep on the MBB beam. It takes a minute.

# %%
from _common import OUT
import matplotlib.pyplot as plt
from sailtopo import Mesh, Problem, optimize, show


def mbb(nelx=90, nely=30):
    mesh = Mesh(nelx, nely)
    prob = Problem(mesh)
    prob.fix(mesh.dofs(mesh.nodes(lambda x, y: x == 0), "x"))
    prob.fix(mesh.dofs(mesh.nodes(lambda x, y: (x == nelx) & (y == 0)), "y"))
    f = prob.new_load()
    f[mesh.dofs(mesh.nodes(lambda x, y: (x == 0) & (y == nely)), "y")] = -1.0
    return mesh, prob


cases = [
    ("no filter (rmin=1 -> identity)", dict(ft=None, rmin=1.0)),
    ("sensitivity filter, rmin=1.5", dict(ft="sensitivity", rmin=1.5)),
    ("density filter, rmin=1.5", dict(ft="density", rmin=1.5)),
    ("density filter, rmin=3", dict(ft="density", rmin=3.0)),
    ("density, rmin=1.5, penal=1.5", dict(ft="density", rmin=1.5, penal=1.5)),
    ("density, rmin=1.5, penal=5", dict(ft="density", rmin=1.5, penal=5.0)),
]

fig, axs = plt.subplots(len(cases), 1, figsize=(7, 2.0 * len(cases)))
for ax, (name, kw) in zip(axs, cases):
    print("\n==", name)
    mesh, prob = mbb()
    res = optimize(prob, volfrac=0.5, maxiter=120, live=False, verbose=False, **kw)
    show(mesh, res.xPhys, ax=ax, title=f"{name}   c = {res.compliance[-1]:.1f}")
fig.tight_layout()
fig.savefig(OUT / "03_filters.png", dpi=150)
plt.show()

# %% [markdown]
# ## Things to discuss
# * Compliance values are NOT directly comparable between a grey design and a
#   crisp one - grey material is "cheating" at low penalty.
# * Larger rmin = thicker members, fewer of them, higher compliance.
#   For a solar sail this is a manufacturability knob (minimum boom/tube diameter).
# * Continuation (start penal = 1, raise gradually to 3+) often finds better
#   designs. Try implementing it: call optimize repeatedly, or add a schedule.
# * Further reading: Sigmund & Petersson (1998) "Numerical instabilities in
#   topology optimization"; Heaviside projection (Guest 2004, Wang 2011) for crisp 0/1.
