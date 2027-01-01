# Topology Optimisation for Space Structures → Solar Sails

2D minimum-compliance topology optimisation (SIMP) written in Python, applied to the
support structure of solar sails. Yousif Egan, October 2026.

## Headline result

Frames optimised for triangle, square, hexagon and octagon sails, with the membrane
attached at the corners or along the edges, under membrane tension, attitude-control
torque and in-plane shear (weights 1, 0.5, 0.5; 8% material budget; 90 x 90 grid).
Designs are compared by specific stiffness A / (compliance x structural mass).

![Sail configuration catalogue](figures/07_configurations.png)

| Shape | Corner attached | Edge attached |
|---|---|---|
| Triangle | 0.00492 | 0.0134 |
| Square | 0.0204 | **0.0222** |
| Hexagon | 0.0156 | 0.0157 |
| Octagon | 0.0151 | 0.0192 |

The edge-attached square gives the highest specific stiffness, about 4.5 times the
corner-attached triangle, and edge attachment beats corner attachment for every shape.
Reproduce with `python lessons/07_unique_configurations.py`. The model is in-plane,
linear and compliance-only (no buckling, out-of-plane or thermal loads); see
"Modelling assumptions" below.

## How the code is organised

A hands-on learning workspace. Every lesson is a runnable Python script with
`# %%` cells (run cell-by-cell in VS Code or Spyder, or top-to-bottom with
`python lessons/0X_*.py`). The small library in `sailtopo/` is meant to be
**read**, not treated as a black box: the whole optimiser is ~200 lines.

## Setup (once)

```powershell
cd $HOME\topopt-solar-sails
python -m venv .venv
.venv\Scripts\Activate.ps1
pip install -r requirements.txt
python lessons\00_check_setup.py
```

In VS Code pick the `.venv` interpreter; in Spyder set *Tools → Preferences →
Python interpreter* to `.venv\Scripts\python.exe` (needs `spyder-kernels`).

## Curriculum

| # | Lesson | Concepts | Output |
|---|--------|----------|--------|
| 01 | `01_fea_basics.py` | Q4 elements, assembly, BCs, mesh convergence, shear locking | `figures/01_cantilever.png` |
| 02 | `02_simp_mbb.py` | Compliance minimisation, SIMP, adjoint sensitivities, OC update | MBB beam |
| 03 | `03_filters_and_penalty.py` | Checkerboards, mesh dependence, density vs sensitivity filters, penalty | parameter sweep |
| 04 | `04_multiple_loads.py` | Load cases vs combined loads; robustness | instability demo |
| 05 | `05_solar_sail_physics.py` | SRP, sail loading σ, characteristic acceleration a_c, lightness β, mass trades | trade plots |
| 06 | `06_sail_support_structure.py` | Passive regions, symmetry groups, tension/torque cases on a square sail | 4 frame designs |
| 07 | `07_unique_configurations.py` | Domain shape as a design variable; triangle→octagon, vertex vs edge attachment | catalogue |
| 08 | `08_my_sail_template.py` | Build your own: cut-outs, petals, custom loads | your design |

Suggested pace: one lesson per session, do the exercises at the bottom of each
file, and log what you learned in `PROGRESS.md`.

## Library map (`sailtopo/`)

- `topopt.py` – `Mesh` (selection helpers), `Problem` (BCs, load cases, FE solve),
  `optimize` (SIMP + filters + OC + passive regions + symmetry), plotting.
- `sail.py` – solar radiation pressure, a_c, β, membrane/boom mass budget.
- `configs.py` – `sail_frame(...)`: polygonal sail domains with hub, attachment
  pads/rim and tension / torque / shear load cases.

## Modelling assumptions (know the limits!)

The sail problems are **in-plane, linear, compliance-only**. Real sail structures
are governed by things this model does not yet see:

1. **Buckling** of slender compression booms (the #1 sizing driver).
2. **Out-of-plane** SRP loading → plate/shell bending, billowing.
3. **Thermal** gradients and CTE mismatch (film vs CFRP booms).
4. **Dynamics**: low natural frequencies vs attitude control.
5. **Membrane mechanics**: wrinkling, tension-field theory, stiffness of the film itself.
6. **Deployment**: the structure must fold/roll (tape-springs, TRAC booms).

## Next steps (stretch roadmap)

- Replace OC with **MMA** (`pip install mmapy` or write your own) → multiple constraints.
- Add a **linear buckling** constraint (geometric stiffness K_G, eigenvalue sensitivities).
- Out-of-plane: Mindlin plate / MITC shell elements, or move to 3D (`top3d` ports).
- Heaviside **projection** + robust formulation for crisp, manufacturable designs.
- Couple to orbit dynamics: maximise a_c-weighted mission performance.
- Check your designs in a real FE tool (e.g. CalculiX, Abaqus/ANSYS if available at uni).

## Reading list

**Topology optimisation**
- Bendsøe & Sigmund, *Topology Optimization: Theory, Methods and Applications* (Springer, 2003) – the textbook.
- Sigmund (2001), "A 99 line topology optimization code written in Matlab", *SMO* 21.
- Andreassen et al. (2011), "Efficient topology optimization in MATLAB using 88 lines of code", *SMO* 43 – this repo follows its logic.
- Sigmund & Maute (2013), "Topology optimization approaches", *SMO* 48 – survey.
- Svanberg (1987), "The method of moving asymptotes", *IJNME* 24.

**Solar sails**
- McInnes, *Solar Sailing: Technology, Dynamics and Mission Applications* (Springer, 2004) – ch. 2 for the physics in lesson 05.
- Fu, Sperber & Eke (2016), "Solar sail technology – A state of the art review", *Progress in Aerospace Sciences*.
- Mission papers: JAXA IKAROS (2010, spin-deployed), The Planetary Society LightSail 2 (2019), NASA ACS3 (2024, composite booms).

**Space structures + optimisation**
- Search "topology optimization deployable space structures", "solar sail boom buckling optimization", "membrane wrinkling tension field".
