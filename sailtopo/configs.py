"""
Ready-made solar-sail support-structure problems (in-plane).

Model: the design domain is the plane of the sail. A central hub (bus) is
clamped. The membrane is attached either at the polygon VERTICES (classic
quadrant sail on booms) or along the EDGES (frame/rim-supported sail), and
pulls inward with its pretension. Extra load cases represent attitude-control
torque and in-plane shear. We minimise compliance for a given material budget.

This is deliberately a first model: it ignores buckling, out-of-plane SRP
loads, thermal strains and the membrane's own stiffness. See README "Next steps".
"""
import numpy as np

from .topopt import Mesh, Problem


def polygon(sides: int, n: int, margin: float = 0.03, rot: float = None):
    """Vertices of a regular polygon centred in an n x n grid, scaled to fit."""
    rot = np.pi / sides if rot is None else rot   # flat bottom edge by default
    th = rot + 2 * np.pi * np.arange(sides) / sides
    v = np.column_stack([np.cos(th), np.sin(th)])
    v *= (0.5 - margin) * n / np.abs(v).max()
    return v + n / 2


def _edge_distances(px, py, verts):
    """Signed distance of points to every edge line (positive = inside)."""
    d = []
    k = len(verts)
    c = verts.mean(axis=0)
    for i in range(k):
        a, b = verts[i], verts[(i + 1) % k]
        t = (b - a) / np.linalg.norm(b - a)
        nrm = np.array([-t[1], t[0]])
        if (c - a) @ nrm < 0:
            nrm = -nrm                     # make the normal point inward
        d.append((px - a[0]) * nrm[0] + (py - a[1]) * nrm[1])
    return np.array(d)                     # (k, npoints)


def _inward_normals(verts):
    c = verts.mean(axis=0)
    out = []
    for i in range(len(verts)):
        a, b = verts[i], verts[(i + 1) % len(verts)]
        t = (b - a) / np.linalg.norm(b - a)
        nrm = np.array([-t[1], t[0]])
        out.append(nrm if (c - a) @ nrm > 0 else -nrm)
    return np.array(out)


def sail_frame(n: int = 100, sides: int = 4, attach: str = "vertices",
               cases=("tension",), hub_radius: float = 6.0, rim_width: float = 2.0,
               pad_radius: float = 3.0, rot: float = None):
    """Build a sail support-structure problem.

    sides  : polygon sides (4 = square, 6 = hexagon, 32+ ~ circle)
    attach : 'vertices' (membrane hangs off boom tips) or 'edges' (rim-tensioned)
    cases  : any of 'tension', 'torque', 'shear'  -> one load case each
    Returns (mesh, problem, passive_void, passive_solid, info)
    """
    mesh = Mesh(n, n)
    verts = polygon(sides, n, rot=rot)
    cx = cy = n / 2

    # --- domain: void outside the polygon -------------------------------- #
    de = _edge_distances(mesh.elem_x, mesh.elem_y, verts)
    dmin_e = de.min(axis=0)
    void = dmin_e < 0

    # --- hub: solid disc, clamped --------------------------------------- #
    r_e = np.hypot(mesh.elem_x - cx, mesh.elem_y - cy)
    solid = r_e < hub_radius
    hub_nodes = mesh.nodes(lambda x, y: np.hypot(x - cx, y - cy) < hub_radius - 1)

    # --- attachment points ---------------------------------------------- #
    dn = _edge_distances(mesh.node_x, mesh.node_y, verts)
    dmin_n = dn.min(axis=0)
    # only load nodes that touch at least one non-void element (sharp vertices
    # can have "inside" nodes whose neighbouring elements are all void)
    inside_n = np.zeros(mesh.nnode, bool)
    inside_n[mesh.edof[~void][:, 0::2] // 2] = True
    if attach == "vertices":
        nodes = []
        for vx, vy in verts:
            dist = np.hypot(mesh.node_x - vx, mesh.node_y - vy)
            dist[~inside_n] = np.inf
            nodes.append(int(np.argmin(dist)))
            solid |= (np.hypot(mesh.elem_x - vx, mesh.elem_y - vy) < pad_radius) & ~void
        nodes = np.array(nodes)
        # tension acts along the line to the hub
        dirs = np.column_stack([cx - mesh.node_x[nodes], cy - mesh.node_y[nodes]])
        dirs /= np.linalg.norm(dirs, axis=1, keepdims=True)
        weights = np.ones(len(nodes))
    elif attach == "edges":
        solid |= (dmin_e >= 0) & (dmin_e < rim_width)            # edge cord / rim
        nodes = np.flatnonzero(inside_n & (dmin_n <= 0.5))
        edge_id = np.argmin(dn[:, nodes], axis=0)
        normals = _inward_normals(verts)
        dirs = normals[edge_id]
        # equal force per unit edge length: each node gets length/count of its edge
        counts = np.bincount(edge_id, minlength=len(verts))
        L = np.linalg.norm(verts - np.roll(verts, -1, axis=0), axis=1)
        weights = L[edge_id] / counts[edge_id]
    else:
        raise ValueError("attach must be 'vertices' or 'edges'")

    prob = Problem(mesh)
    prob.fix(mesh.dofs(hub_nodes))
    rx, ry = mesh.node_x[nodes] - cx, mesh.node_y[nodes] - cy
    r = np.hypot(rx, ry)
    for case in cases:
        if case == "tension":
            fx, fy = dirs[:, 0] * weights, dirs[:, 1] * weights
        elif case == "torque":                 # tangential, counter-clockwise
            fx, fy = -ry / r * weights, rx / r * weights
        elif case == "shear":                  # uniform in-plane push in +x
            fx, fy = weights.copy(), np.zeros_like(weights)
        else:
            raise ValueError(f"unknown load case {case!r}")
        f = prob.new_load()
        np.add.at(f, 2 * nodes, fx)
        np.add.at(f, 2 * nodes + 1, fy)
        f /= np.abs(f).sum()                   # normalise so cases are comparable

    info = dict(vertices=verts, attach_nodes=nodes)
    return mesh, prob, void, solid, info
