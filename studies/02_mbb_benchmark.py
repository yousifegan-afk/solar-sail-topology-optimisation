# %% [markdown]
# # Study 02 - SIMP on the classic MBB beam
#
# Problem:  minimise compliance  c(x) = f^T u(x)   (= 2 x strain energy)
#           subject to           K(x) u = f
#                                sum(x_e) <= V* (volume fraction)
#                                0 <= x_e <= 1
#
# SIMP: E(x_e) = Emin + x_e^p (E0 - Emin),  p = 3.
# Sensitivity (self-adjoint for compliance):  dc/dx_e = -p x_e^(p-1) E0 u_e^T k0 u_e
# Update: Optimality Criteria (OC) - grow elements whose strain energy density is
# above average, shrink the rest, with a bisection on the volume Lagrange multiplier.
#
# The MBB beam: simply supported beam with a central point load. By symmetry we
# model only the left half: symmetry roller on the left edge, roller at bottom right.
# The optimiser is sailtopo/topopt.py:optimize (~60 lines).

# %%
from _common import OUT
import matplotlib.pyplot as plt
from sailtopo import Mesh, Problem, optimize, show, show_loads

nelx, nely = 120, 40
mesh = Mesh(nelx, nely)
prob = Problem(mesh)

left = mesh.nodes(lambda x, y: x == 0)
bottom_right = mesh.nodes(lambda x, y: (x == nelx) & (y == 0))
prob.fix(mesh.dofs(left, "x"))            # symmetry plane
prob.fix(mesh.dofs(bottom_right, "y"))    # roller support

f = prob.new_load()
top_left = mesh.nodes(lambda x, y: (x == 0) & (y == nely))
f[mesh.dofs(top_left, "y")] = -1.0

# %%
res = optimize(prob, volfrac=0.5, penal=3.0, rmin=2.0, ft="density", title="MBB")

fig, axs = plt.subplots(3, 1, figsize=(8, 8))
show_loads(mesh, prob, ax=show(mesh, res.xPhys * 0, ax=axs[0], title="Problem setup"))
show(mesh, res.xPhys, ax=axs[1], title=f"Optimised half-MBB, c = {res.compliance[-1]:.1f}")
axs[2].plot(res.compliance); axs[2].set_xlabel("iteration"); axs[2].set_ylabel("compliance")
axs[2].set_yscale("log")
fig.tight_layout()
fig.savefig(OUT / "02_mbb.png", dpi=150)
plt.show()
