"""
Minimal, readable 2D topology optimisation (SIMP) for learning.

Based on the logic of Andreassen et al. (2011) "Efficient topology optimization
in MATLAB using 88 lines of code", rewritten in Python with a small API so the
lessons can set up arbitrary domains, loads, passive regions and symmetry.

Conventions
-----------
* Square bilinear (Q4) plane-stress elements of unit size and unit thickness.
* Domain is nelx x nely elements.  Physical x points right, y points UP.
* Element e is stored column-major (same ordering as top88):  e = ix*nely + iy_top
  where iy_top counts rows from the TOP.  Use Mesh.to_image(x) to get a 2D array
  you can imshow directly.
* Node n has dofs 2n (x) and 2n+1 (y).
"""
from __future__ import annotations

from dataclasses import dataclass, field

import matplotlib
import matplotlib.pyplot as plt
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla


# --------------------------------------------------------------------------- #
# Element stiffness                                                            #
# --------------------------------------------------------------------------- #
def element_stiffness(nu: float = 0.3) -> np.ndarray:
    """8x8 stiffness of a unit-square Q4 plane-stress element with E = 1.

    Dof order: lower-left, lower-right, upper-right, upper-left (x, y each).
    """
    A11 = np.array([[12, 3, -6, -3], [3, 12, 3, 0], [-6, 3, 12, -3], [-3, 0, -3, 12]])
    A12 = np.array([[-6, -3, 0, 3], [-3, -6, -3, -6], [0, -3, -6, 3], [3, -6, 3, -6]])
    B11 = np.array([[-4, 3, -2, 9], [3, -4, -9, 4], [-2, -9, -4, -3], [9, 4, -3, -4]])
    B12 = np.array([[2, -3, 4, -9], [-3, 2, 9, -2], [4, 9, 2, 3], [-9, -2, 3, 2]])
    A = np.block([[A11, A12], [A12.T, A11]])
    B = np.block([[B11, B12], [B12.T, B11]])
    return (A + nu * B) / (24 * (1 - nu**2))


# --------------------------------------------------------------------------- #
# Mesh                                                                         #
# --------------------------------------------------------------------------- #
class Mesh:
    """Structured grid of unit Q4 elements with helpers for picking nodes/elements."""

    def __init__(self, nelx: int, nely: int):
        self.nelx, self.nely = nelx, nely
        self.nel = nelx * nely
        self.nnode = (nelx + 1) * (nely + 1)
        self.ndof = 2 * self.nnode

        # node coordinates (y up)
        n = np.arange(self.nnode)
        ix, iy_top = n // (nely + 1), n % (nely + 1)
        self.node_x = ix.astype(float)
        self.node_y = (nely - iy_top).astype(float)

        # element -> dof connectivity
        e = np.arange(self.nel)
        ex, ey_top = e // nely, e % nely
        n_tl = (nely + 1) * ex + ey_top          # top-left node of each element
        n_ll = n_tl + 1                          # lower-left
        n_lr = n_ll + (nely + 1)                 # lower-right
        n_ur = n_tl + (nely + 1)                 # upper-right
        nodes = np.stack([n_ll, n_lr, n_ur, n_tl], axis=1)
        self.edof = np.empty((self.nel, 8), dtype=int)
        self.edof[:, 0::2] = 2 * nodes
        self.edof[:, 1::2] = 2 * nodes + 1

        # element centroids (y up)
        self.elem_x = ex + 0.5
        self.elem_y = nely - ey_top - 0.5

        # sparse assembly index pattern
        self.iK = np.kron(self.edof, np.ones((8, 1), dtype=int)).ravel()
        self.jK = np.kron(self.edof, np.ones((1, 8), dtype=int)).ravel()

    # ---- selection helpers ------------------------------------------------ #
    def nodes(self, where) -> np.ndarray:
        """Node ids where `where(x, y)` is True.  e.g. mesh.nodes(lambda x, y: x == 0)"""
        return np.flatnonzero(where(self.node_x, self.node_y))

    def elements(self, where) -> np.ndarray:
        """Boolean mask of elements whose centroid satisfies `where(x, y)`."""
        return np.asarray(where(self.elem_x, self.elem_y), dtype=bool)

    @staticmethod
    def dofs(nodes, direction: str = "xy") -> np.ndarray:
        nodes = np.atleast_1d(nodes)
        out = []
        if "x" in direction:
            out.append(2 * nodes)
        if "y" in direction:
            out.append(2 * nodes + 1)
        return np.sort(np.concatenate(out))

    def to_image(self, x: np.ndarray) -> np.ndarray:
        """Element vector -> (nely, nelx) image with row 0 at the top."""
        return np.asarray(x).reshape((self.nely, self.nelx), order="F")


# --------------------------------------------------------------------------- #
# Problem definition + FE solve                                                #
# --------------------------------------------------------------------------- #
@dataclass
class Problem:
    mesh: Mesh
    E0: float = 1.0
    Emin: float = 1e-9
    nu: float = 0.3
    fixed: np.ndarray = field(default_factory=lambda: np.array([], dtype=int))
    loads: list = field(default_factory=list)  # list of (ndof,) load vectors

    def __post_init__(self):
        self.KE = element_stiffness(self.nu)

    def fix(self, dofs):
        self.fixed = np.union1d(self.fixed, np.asarray(dofs, dtype=int))

    def new_load(self) -> np.ndarray:
        """Append an empty load case and return it so you can fill it in place."""
        f = np.zeros(self.mesh.ndof)
        self.loads.append(f)
        return f

    @property
    def free(self):
        return np.setdiff1d(np.arange(self.mesh.ndof), self.fixed)

    def stiffness(self, xPhys: np.ndarray, penal: float = 3.0) -> sp.csc_matrix:
        m = self.mesh
        Ee = self.Emin + xPhys**penal * (self.E0 - self.Emin)
        sK = (self.KE.ravel()[:, None] * Ee[None, :]).ravel(order="F")
        K = sp.coo_matrix((sK, (m.iK, m.jK)), shape=(m.ndof, m.ndof)).tocsc()
        return K

    def solve(self, xPhys: np.ndarray, penal: float = 3.0) -> np.ndarray:
        """Return displacements U with shape (ndof, n_loadcases)."""
        if not self.loads:
            raise ValueError("No load cases defined - use problem.new_load().")
        K = self.stiffness(xPhys, penal)
        free = self.free
        F = np.column_stack(self.loads)
        U = np.zeros_like(F)
        lu = spla.splu(K[free][:, free].tocsc())  # factorise once, reuse for all loads
        U[free] = lu.solve(F[free])
        return U

    def element_energy(self, U: np.ndarray) -> np.ndarray:
        """u_e^T k0 u_e for every element and load case -> (nel, nload)."""
        Ue = U[self.mesh.edof]                     # (nel, 8, nload)
        return np.einsum("eil,ij,ejl->el", Ue, self.KE, Ue)


# --------------------------------------------------------------------------- #
# Filters and symmetry                                                         #
# --------------------------------------------------------------------------- #
def density_filter_matrix(mesh: Mesh, rmin: float):
    """Linear 'hat' filter H (sparse) and its row sums Hs."""
    nelx, nely = mesh.nelx, mesh.nely
    ex, ey = np.meshgrid(np.arange(nelx), np.arange(nely), indexing="xy")
    e1 = ex * nely + ey
    r = int(np.ceil(rmin)) - 1
    I, J, S = [], [], []
    for dx in range(-r, r + 1):
        for dy in range(-r, r + 1):
            w = rmin - np.hypot(dx, dy)
            if w <= 0:
                continue
            x2, y2 = ex + dx, ey + dy
            ok = (x2 >= 0) & (x2 < nelx) & (y2 >= 0) & (y2 < nely)
            I.append(e1[ok]); J.append((x2 * nely + y2)[ok]); S.append(np.full(ok.sum(), w))
    H = sp.coo_matrix((np.concatenate(S), (np.concatenate(I), np.concatenate(J))),
                      shape=(mesh.nel, mesh.nel)).tocsr()
    Hs = np.asarray(H.sum(axis=1)).ravel()
    return H, Hs


def symmetry_maps(mesh: Mesh, kind: str | None) -> list[np.ndarray]:
    """Index permutations representing a symmetry group of the element grid.

    kind: None, 'x' (mirror about vertical centre line), 'y' (about horizontal),
          'xy' (both mirrors), 'c4' (4-fold rotational), 'd4' (rotations + mirrors).
    'c4'/'d4' need a square grid.
    """
    E = np.arange(mesh.nel).reshape((mesh.nely, mesh.nelx), order="F")
    f = lambda A: A.ravel(order="F")
    if kind is None:
        return [f(E)]
    if kind == "x":
        return [f(E), f(E[:, ::-1])]
    if kind == "y":
        return [f(E), f(E[::-1, :])]
    if kind == "xy":
        return [f(E), f(E[:, ::-1]), f(E[::-1, :]), f(E[::-1, ::-1])]
    if kind in ("c4", "d4"):
        if mesh.nelx != mesh.nely:
            raise ValueError("c4/d4 symmetry needs nelx == nely")
        rots = [np.rot90(E, k) for k in range(4)]
        if kind == "d4":
            rots += [R[:, ::-1] for R in rots]
        return [f(R) for R in rots]
    raise ValueError(f"unknown symmetry {kind!r}")


# --------------------------------------------------------------------------- #
# Optimiser                                                                    #
# --------------------------------------------------------------------------- #
@dataclass
class Result:
    x: np.ndarray          # design variables
    xPhys: np.ndarray      # physical (filtered) densities
    compliance: list
    volume: list
    U: np.ndarray


def optimize(problem: Problem, volfrac: float = 0.4, penal: float = 3.0,
             rmin: float = 1.5, ft: str = "density", maxiter: int = 200,
             tol: float = 0.01, move: float = 0.2,
             passive_void=None, passive_solid=None, symmetry: str | None = None,
             load_weights=None, live: bool = True, verbose: bool = True,
             title: str = "") -> Result:
    """Minimum-compliance SIMP with an Optimality Criteria update.

    volfrac        : allowed material fraction of the DESIGNABLE region (passive
                     solid elements are extra, passive void ones don't count)
    ft             : 'density' (recommended) or 'sensitivity' filter, or None
    passive_void   : bool mask of elements forced to 0 (holes, outside the domain)
    passive_solid  : bool mask of elements forced to 1 (hubs, attachment pads)
    symmetry       : see symmetry_maps()
    load_weights   : weights for summing compliance of multiple load cases
    """
    mesh = problem.mesh
    nel = mesh.nel
    void = np.zeros(nel, bool) if passive_void is None else np.asarray(passive_void, bool)
    solid = np.zeros(nel, bool) if passive_solid is None else np.asarray(passive_solid, bool)
    nload = len(problem.loads)
    w = np.ones(nload) if load_weights is None else np.asarray(load_weights, float)

    H, Hs = density_filter_matrix(mesh, rmin)
    sym = symmetry_maps(mesh, symmetry)
    design = ~void & ~solid
    target = volfrac * np.count_nonzero(design) + np.count_nonzero(solid & ~void)

    def apply_passive(v):
        v = v.copy(); v[void] = 0.0; v[solid] = 1.0
        return v

    def physical(v):
        return apply_passive(H @ v / Hs) if ft == "density" else apply_passive(v)

    x = apply_passive(np.full(nel, volfrac))
    xPhys = physical(x)

    live = live and matplotlib.get_backend().lower() != "agg"
    if live:
        plt.ion()
        fig, ax = plt.subplots(num=title or "topology optimisation")
        im = ax.imshow(-mesh.to_image(xPhys), cmap="gray", vmin=-1, vmax=0,
                       interpolation="none")
        ax.axis("off")

    hist_c, hist_v = [], []
    change, it = 1.0, 0
    while change > tol and it < maxiter:
        it += 1
        U = problem.solve(xPhys, penal)
        ce = problem.element_energy(U) @ w                       # weighted over loads
        Ee = problem.Emin + xPhys**penal * (problem.E0 - problem.Emin)
        c = float(Ee @ ce)
        dc = -penal * xPhys ** (penal - 1) * (problem.E0 - problem.Emin) * ce
        dv = np.ones(nel)

        # chain rule through the filter
        if ft == "sensitivity":
            dc = H @ (x * dc) / Hs / np.maximum(1e-3, x)
        elif ft == "density":
            dc = H @ (dc / Hs)
            dv = H @ (dv / Hs)

        # enforce symmetry by averaging sensitivities over the symmetry group
        if len(sym) > 1:
            dc = np.mean([dc[p] for p in sym], axis=0)
            dv = np.mean([dv[p] for p in sym], axis=0)

        # Optimality Criteria update, bisection on the volume multiplier
        l1, l2 = 0.0, 1e9
        B = np.maximum(-dc, 0.0) / dv
        while (l2 - l1) / (l1 + l2 + 1e-30) > 1e-4:
            lmid = 0.5 * (l1 + l2)
            xnew = np.clip(x * np.sqrt(B / lmid), np.maximum(0, x - move), np.minimum(1, x + move))
            xnew = apply_passive(xnew)
            xPhysNew = physical(xnew)
            if xPhysNew[~void].sum() > target:
                l1 = lmid
            else:
                l2 = lmid
        change = float(np.abs(xnew - x).max())
        x, xPhys = xnew, xPhysNew
        hist_c.append(c); hist_v.append(xPhys[design].mean())

        if verbose and (it % 10 == 0 or it == 1):
            print(f"it {it:4d}  c = {c:11.4f}  vol = {hist_v[-1]:.3f}  change = {change:.3f}")
        if live and it % 2 == 0:
            im.set_data(-mesh.to_image(xPhys)); plt.pause(0.001)

    if verbose:
        print(f"done after {it} iterations, compliance = {hist_c[-1]:.4f}")
    if live:
        plt.ioff()
        plt.close(fig)
    return Result(x, xPhys, hist_c, hist_v, U)


# --------------------------------------------------------------------------- #
# Plotting                                                                     #
# --------------------------------------------------------------------------- #
def show(mesh: Mesh, xPhys: np.ndarray, ax=None, title: str = ""):
    """Black = material, white = void."""
    if ax is None:
        _, ax = plt.subplots()
    ax.imshow(-mesh.to_image(xPhys), cmap="gray", vmin=-1, vmax=0, interpolation="none")
    ax.set_title(title)
    ax.axis("off")
    return ax


def show_loads(mesh: Mesh, problem: Problem, ax=None, scale: float = None):
    """Overlay fixed nodes and load arrows on an image axis (pixel coordinates)."""
    if ax is None:
        _, ax = plt.subplots()
    px = mesh.node_x - 0.5
    py = mesh.nely - mesh.node_y - 0.5
    fixed_nodes = np.unique(problem.fixed // 2)
    ax.plot(px[fixed_nodes], py[fixed_nodes], "b^", ms=3, label="fixed")
    colors = plt.rcParams["axes.prop_cycle"].by_key()["color"]
    for k, F in enumerate(problem.loads):
        fx, fy = F[0::2], F[1::2]
        nz = np.flatnonzero(np.hypot(fx, fy))
        if nz.size == 0:
            continue
        nz = nz[:: max(1, nz.size // 40)]          # distributed loads: draw ~40 arrows
        s = scale or 0.08 * max(mesh.nelx, mesh.nely) / np.hypot(fx[nz], fy[nz]).max()
        ax.quiver(px[nz], py[nz], fx[nz] * s, -fy[nz] * s, angles="xy", scale_units="xy",
                  scale=1, color=colors[(k + 1) % len(colors)], width=0.004, label=f"load {k}")
    ax.legend(loc="upper right", fontsize=7)
    return ax
