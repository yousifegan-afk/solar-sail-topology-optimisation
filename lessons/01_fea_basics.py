# %% [markdown]
# # Lesson 01 - The finite element model under every topology optimiser
#
# Topology optimisation is "FEA in a loop". Before optimising anything, make
# sure you trust the analysis. Here we model a cantilever (L = 8, H = 1) with
# Q4 plane-stress elements and compare the tip deflection with beam theory.
#
# Things to notice:
# * K u = f, assembled from one 8x8 element matrix k0 scaled per element.
#   In SIMP each element's stiffness is E(x_e) * k0, so assembly is cheap.
# * Full-integration Q4 elements are too stiff in bending ("shear locking")
#   when the mesh is coarse - convergence from below.
# * The problem is scale-free: L/H matters, not absolute size.

# %%
from _common import OUT
import numpy as np
import matplotlib.pyplot as plt
from sailtopo import Mesh, Problem, element_stiffness

k0 = element_stiffness(nu=0.3)
print("k0 is symmetric:", np.allclose(k0, k0.T))
print("k0 eigenvalues (3 zeros = 2 translations + 1 rotation):")
print(np.round(np.linalg.eigvalsh(k0), 4))

# %% Beam theory reference (unit thickness, E = 1, P = 1)
E, nu, P = 1.0, 0.3, 1.0
L_over_H = 8
G = E / (2 * (1 + nu))
d_bernoulli = 4 * P * L_over_H**3 / E            # P L^3 / (3 E I),  I = H^3/12
d_timoshenko = d_bernoulli + P * L_over_H / (5 / 6 * G)
print(f"Euler-Bernoulli tip deflection: {d_bernoulli:.1f}")
print(f"Timoshenko tip deflection     : {d_timoshenko:.1f}")


# %% Mesh convergence study
def cantilever_tip(n):
    mesh = Mesh(L_over_H * n, n)
    prob = Problem(mesh, nu=nu)
    prob.fix(mesh.dofs(mesh.nodes(lambda x, y: x == 0)))           # clamp left edge
    f = prob.new_load()
    tip = mesh.nodes(lambda x, y: x == mesh.nelx)
    f[mesh.dofs(tip, "y")] = -P / len(tip)                          # shear load at tip
    U = prob.solve(np.ones(mesh.nel))[:, 0]
    return -U[mesh.dofs(tip, "y")].mean(), mesh, U


ns = [1, 2, 4, 8, 16]
tips = []
for n in ns:
    d, mesh, U = cantilever_tip(n)
    tips.append(d)
    print(f"n = {n:2d} elements through thickness -> tip = {d:8.1f}")

fig, axs = plt.subplots(1, 2, figsize=(11, 3.5))
axs[0].semilogx(ns, tips, "o-", label="Q4 FEA")
axs[0].axhline(d_timoshenko, color="k", ls="--", label="Timoshenko")
axs[0].axhline(d_bernoulli, color="gray", ls=":", label="Euler-Bernoulli")
axs[0].set_xlabel("elements through thickness"); axs[0].set_ylabel("tip deflection")
axs[0].legend(); axs[0].set_title("Mesh convergence")

# deformed shape of the finest mesh
s = 0.3 * mesh.nely / tips[-1]
axs[1].plot(mesh.node_x + s * U[0::2], mesh.node_y + s * U[1::2], ",k")
axs[1].set_aspect("equal"); axs[1].set_title("Deformed shape (scaled)")
fig.tight_layout()
fig.savefig(OUT / "01_cantilever.png", dpi=150)
plt.show()

# %% [markdown]
# ## Exercises
# 1. Why does k0 have exactly three zero eigenvalues? What happens to K if you
#    forget to fix any dofs?
# 2. Replace the clamp with a pin at the top-left node and a roller below it.
#    How much does the tip deflection change and why?
# 3. Set x_e = 0.5 everywhere. With SIMP (penal = 3) the stiffness is 0.125 E,
#    not 0.5 E. Predict the tip deflection, then check it.  This is the whole
#    trick of SIMP: intermediate densities are uneconomical.
