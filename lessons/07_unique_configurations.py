# %% [markdown]
# # Lesson 07 - Exploring unconventional sail configurations
#
# Now the domain shape itself is a design decision. Classic sails are square
# (4 booms) - but hexagonal, triangular and near-circular sails trade boom count,
# membrane area per boom, and load paths differently.
#
# For each shape we compare vertex-attached vs edge-attached membranes under
# tension + torque + shear. The goal is not "the answer" but a CATALOGUE of
# topologies to reason about and refine.
#
# Fair comparison tip: each shape has a different area. Compare designs by
#   specific stiffness ~ 1 / (compliance * structural mass).

# %%
from _common import OUT
import numpy as np
import matplotlib.pyplot as plt
from sailtopo import optimize, show, sail_frame

N = 90
VOLFRAC = 0.08   # of the designable area; hub, pads and rims come on top
CASES = ("tension", "torque", "shear")
WEIGHTS = [1.0, 0.5, 0.5]

shapes = [
    ("Triangle", 3, None, "x"),
    ("Square", 4, None, "xy"),
    ("Hexagon", 6, None, "xy"),
    ("Octagon", 8, None, "xy"),
]

rows = []
for attach in ("vertices", "edges"):
    for name, sides, rot, sym in shapes:
        label = f"{name} / {attach}"
        print(f"\n===== {label} =====")
        rot = -np.pi / 2 if sides == 3 else rot      # triangle: point down, flat top
        mesh, prob, void, solid, info = sail_frame(N, sides=sides, attach=attach,
                                                   cases=CASES, rot=rot)
        # shear in +x breaks left/right mirror symmetry, so only keep up/down mirror
        sym_ok = {"xy": "y", "x": None}.get(sym, sym)
        res = optimize(prob, volfrac=VOLFRAC, rmin=2.0, passive_void=void, passive_solid=solid,
                       symmetry=sym_ok, load_weights=WEIGHTS, maxiter=150, live=False,
                       verbose=False)
        area = np.count_nonzero(~void)
        mass = res.xPhys[~void].sum()
        rows.append((label, mesh, res, res.compliance[-1], mass, area))
        print(f"compliance {res.compliance[-1]:.4g}  structural 'mass' {mass:.0f}  sail area {area}")

# %%
fig, axs = plt.subplots(2, len(shapes), figsize=(3.6 * len(shapes), 7.5))
for ax, (label, mesh, res, c, m, A) in zip(axs.ravel(), rows):
    show(mesh, res.xPhys, ax=ax, title=f"{label}\nA/(c*m) = {A / (c * m):.3g}")
fig.tight_layout()
fig.savefig(OUT / "07_configurations.png", dpi=150)
plt.show()

# %% [markdown]
# ## Where to go from here (your project)
# * Copy lessons/08_my_sail_template.py and invent: spiral/heliogyro blades,
#   multi-hub sails, sails with cut-outs for reflectivity-control panels,
#   non-convex (star) domains, or segmented sails with several attachment rings.
# * Add physics, in roughly this order of value:
#     1. Out-of-plane SRP load -> plate/shell elements (bending of the frame)
#     2. Linear buckling constraint (eigenvalue problem of K + lambda K_G)
#     3. Thermal load case (sail sees ~100+ K gradients entering eclipse)
#     4. Eigenfrequency constraint (attitude control bandwidth)
#     5. Design-dependent loads: spinning sails (centrifugal body force)
# * Replace OC with MMA (Svanberg 1987) once you have more than one constraint.
