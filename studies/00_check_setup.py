"""Quick check that the environment works (runs in a few seconds)."""
from _common import OUT
import numpy as np
import scipy
import matplotlib
from sailtopo import Mesh, Problem, optimize

print("numpy", np.__version__, "| scipy", scipy.__version__, "| matplotlib", matplotlib.__version__)

mesh = Mesh(30, 10)
prob = Problem(mesh)
prob.fix(mesh.dofs(mesh.nodes(lambda x, y: x == 0)))
f = prob.new_load()
f[mesh.dofs(mesh.nodes(lambda x, y: (x == 30) & (y == 0)), "y")] = -1
res = optimize(prob, volfrac=0.5, maxiter=30, live=False, verbose=False)
print(f"tiny cantilever optimised: compliance {res.compliance[0]:.1f} -> {res.compliance[-1]:.1f}")
print("All good. Outputs will be saved to", OUT)
