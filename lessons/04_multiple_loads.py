# %% [markdown]
# # Lesson 04 - Multiple load cases (why space structures need them)
#
# A spacecraft structure never sees one load. A sail frame sees membrane
# pretension, attitude-control torques, thermal gradients, deployment loads...
#
# Key idea: optimising for a COMBINED load (F1 + F2 applied together) is not the
# same as optimising for TWO LOAD CASES (minimise w1*c1 + w2*c2). Combined
# loads can cancel, and the optimiser happily produces a structure that is
# unstable for either load alone.
#
# Example: square domain clamped on the left, two loads at the right edge
# pointing up and down.

# %%
from _common import OUT
import matplotlib.pyplot as plt
from sailtopo import Mesh, Problem, optimize, show, show_loads

n = 60
mesh = Mesh(n, n)
clamp = mesh.dofs(mesh.nodes(lambda x, y: x == 0))
upper = mesh.nodes(lambda x, y: (x == n) & (y == 3 * n // 4))
lower = mesh.nodes(lambda x, y: (x == n) & (y == n // 4))

# (a) both forces in one load vector
pa = Problem(mesh); pa.fix(clamp)
f = pa.new_load(); f[mesh.dofs(upper, "y")] = 1.0; f[mesh.dofs(lower, "y")] = -1.0

# (b) two separate load cases
pb = Problem(mesh); pb.fix(clamp)
f1 = pb.new_load(); f1[mesh.dofs(upper, "y")] = 1.0
f2 = pb.new_load(); f2[mesh.dofs(lower, "y")] = -1.0

ra = optimize(pa, volfrac=0.3, rmin=2.0, title="combined load")
rb = optimize(pb, volfrac=0.3, rmin=2.0, title="two load cases")

fig, axs = plt.subplots(1, 3, figsize=(12, 4))
show_loads(mesh, pb, ax=show(mesh, ra.xPhys * 0, ax=axs[0], title="Setup"))
show(mesh, ra.xPhys, ax=axs[1], title="Single combined load")
show(mesh, rb.xPhys, ax=axs[2], title="Two load cases")
fig.tight_layout()
fig.savefig(OUT / "04_multiple_loads.png", dpi=150)

# %% Check: how does the combined-load design perform if only ONE force acts?
import numpy as np
for name, r in [("combined-load design", ra), ("multi-load design", rb)]:
    U = pb.solve(r.xPhys)
    c = [float(pb.loads[k] @ U[:, k]) for k in range(2)]
    print(f"{name:22s}: compliance under F1 alone = {c[0]:10.2f}, F2 alone = {c[1]:10.2f}")
plt.show()

# %% [markdown]
# ## Exercises
# 1. Change load_weights=[1, 0.2]. How does the design bias?
# 2. Minimising the weighted sum is not the same as minimising the WORST case.
#    Research "min-max compliance" or the bound formulation (Bendsoe & Sigmund
#    section 1.5) - you will need MMA instead of OC to solve it.
