# %% [markdown]
# # Lesson 06 - Optimising the support structure of a square solar sail
#
# Design domain: the plane of a square sail. Black = structure (booms, frame),
# white = membrane only (no structural stiffness in this model).
#   * hub (spacecraft bus) at the centre: solid and clamped
#   * membrane pretension pulls the attachment points inward
#   * optional attitude-control TORQUE case (e.g. tip vanes / sail shift)
#
# Questions to answer by running it:
#   1. With corner attachment and tension only, do we rediscover diagonal booms?
#   2. What does adding torque do? Does C4 symmetry give a "pinwheel"?
#   3. What if the membrane is tensioned along its edges instead (frame sail)?
#
# Expect ~1-3 minutes per design on a laptop.

# %%
from _common import OUT
import matplotlib.pyplot as plt
from sailtopo import optimize, show, show_loads, sail_frame

N = 100          # elements per side
# fraction of the designable sail area that may be "structure" (the hub, pads
# and rims are forced solid ON TOP of this budget)
VOLFRAC = 0.08

designs = [
    ("Corners, tension", dict(attach="vertices", cases=("tension",)), "d4", [1]),
    ("Corners, tension + torque", dict(attach="vertices", cases=("tension", "torque")), "c4", [1, 1]),
    ("Edges, tension", dict(attach="edges", cases=("tension",)), "d4", [1]),
    ("Edges, tension + torque", dict(attach="edges", cases=("tension", "torque")), "c4", [1, 1]),
]

results = []
for name, kw, sym, w in designs:
    print(f"\n===== {name} =====")
    mesh, prob, void, solid, info = sail_frame(N, sides=4, **kw)
    res = optimize(prob, volfrac=VOLFRAC, rmin=2.0, passive_void=void, passive_solid=solid,
                   symmetry=sym, load_weights=w, maxiter=150, title=name)
    results.append((name, mesh, prob, res))

# %%
fig, axs = plt.subplots(2, len(results), figsize=(4 * len(results), 8))
for j, (name, mesh, prob, res) in enumerate(results):
    show_loads(mesh, prob, ax=show(mesh, res.xPhys * 0, ax=axs[0, j], title=name))
    show(mesh, res.xPhys, ax=axs[1, j], title=f"c = {res.compliance[-1]:.3g}")
fig.tight_layout()
fig.savefig(OUT / "06_square_sail_frames.png", dpi=150)
plt.show()

# %% [markdown]
# ## Interpreting the results (do this before moving on!)
# * "Corners, tension" probably did NOT give you diagonal booms - you get a
#   closed compression ring that never touches the hub. Why? Four equal inward
#   forces are SELF-EQUILIBRATED: the hub needs to react nothing, so connecting
#   to it is wasted material. Real sails need hub connections because of the
#   other load cases (torque, shear, asymmetric billowing). Lesson: your load
#   cases define your design - a missing load case = a missing member.
# * Compliance values are only comparable between designs with the SAME loads.
# * Compression members here would buckle in reality. Thin booms in compression
#   are THE critical failure mode of sails - our model is blind to it.
#   Corners-tension designs are pure compression struts; edge designs use
#   arches + ties. Which would you trust more after adding buckling?
# * Mass: if the domain is a 30 m sail and the "structure" is a 50 um CFRP
#   laminate (1600 kg/m^3), structural mass =
#   res.xPhys.mean() * 900 m^2 * 50e-6 m * 1600 kg/m^3.
#   Compute it, plug into sail.characteristic_acceleration, compare with booms.
#
# ## Exercises
# 1. Sweep the volume fraction from 0.04 to 0.2. Plot compliance x volume (a mass-normalised
#    stiffness metric) vs volume.
# 2. Change load_weights for the torque case to 0.2 and 5. Watch the topology move.
# 3. Turn off symmetry (symmetry=None). Does the optimiser break symmetry? Why
#    might an asymmetric design ever be better?
