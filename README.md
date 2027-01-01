# Solar Sail Support Structure Topology Optimisation

2D minimum-compliance topology optimisation (SIMP) in Python, used to find light, stiff
support structures for solar sails and to compare sail shapes and membrane attachment
methods. Yousif Egan, October 2026.

## Result

Frames were optimised for triangle, square, hexagon and octagon sails, with the membrane
attached either at the corners (boom tips) or along the edges (a tensioned rim), under
three load cases: membrane tension, attitude-control torque and in-plane shear
(weights 1, 0.5, 0.5). Material budget 8% of the designable area, 90 x 90 elements.
Because the shapes have different areas, designs are compared by specific stiffness
A / (compliance x structural mass).

![Sail configuration catalogue](figures/07_configurations.png)

| Shape | Corner attached | Edge attached |
|---|---|---|
| Triangle | 0.00492 | 0.0134 |
| Square | 0.0204 | **0.0222** |
| Hexagon | 0.0156 | 0.0157 |
| Octagon | 0.0151 | 0.0192 |

* The edge-attached square has the highest specific stiffness, about 4.5 times the
  corner-attached triangle.
* Edge attachment beats corner attachment for every shape: a tensioned rim carries the
  membrane load as a continuous ring, while corner attachment concentrates it at a few
  pads that must be carried back to the hub by long struts.
* With corner attachment and membrane tension alone, the optimiser does not produce
  diagonal booms. Four equal inward loads are self-equilibrated, so it builds a closed
  compression ring that never touches the hub. The torque and shear cases are what tie
  the structure to the spacecraft (`studies/06_square_sail_frames.py`).

Reproduce with `python studies/07_sail_configurations.py`.

## Method

* **Analysis:** bilinear (Q4) plane-stress elements on a structured grid, E = 1,
  ν = 0.3, sparse assembly, one factorisation per iteration reused for all load cases.
* **Material model:** SIMP, E(ρ) = E_min + ρ^p (E0 − E_min), p = 3, E_min = 1e-9.
* **Objective:** minimise the weighted sum of compliance over the load cases, subject
  to a volume limit.
* **Sensitivities:** compliance is self-adjoint, so dc/dρ_e = −p ρ_e^(p−1) (E0 − E_min) u_eᵀ k0 u_e
  from the same solve.
* **Filter:** density filter (radius 2 elements in the sail studies) to remove
  checkerboards and mesh dependence, with the chain rule applied to the gradients.
* **Update:** optimality criteria with a move limit of 0.2 and bisection on the volume
  multiplier; stop when the largest change is below 0.01 or at the iteration limit.
* **Sail set-up:** a clamped solid hub, solid attachment pads (corners) or a solid rim
  (edges), void outside the polygon. Each load case is normalised so the cases are
  comparable across shapes. Symmetry is imposed by averaging sensitivities over the
  symmetry group; the shear case breaks left-right symmetry, so only the up-down mirror
  is used in the shape comparison.

The optimiser follows the structure of Andreassen et al. (2011), "Efficient topology
optimization in MATLAB using 88 lines of code", rewritten in Python with an API for
arbitrary domains, passive regions, multiple load cases and symmetry.

## Verification

| Study | Check |
|---|---|
| `01_fea_verification.py` | Cantilever tip deflection against beam theory with mesh refinement; shear locking of coarse Q4 meshes |
| `02_mbb_benchmark.py` | MBB beam, the standard SIMP benchmark |
| `03_filter_penalty_study.py` | Checkerboards without a filter, mesh dependence, density vs sensitivity filter, penalty sweep |
| `04_multiple_load_cases.py` | Separate load cases vs one combined load (combined loads can cancel and give unstable designs) |

## Studies

| # | Script | Content | Figure |
|---|---|---|---|
| 00 | `00_check_setup.py` | Environment check | |
| 01 | `01_fea_verification.py` | FE verification | `figures/01_cantilever.png` |
| 02 | `02_mbb_benchmark.py` | SIMP benchmark | `figures/02_mbb.png` |
| 03 | `03_filter_penalty_study.py` | Filter and penalty study | `figures/03_filters.png` |
| 04 | `04_multiple_load_cases.py` | Load cases vs combined load | `figures/04_multiple_loads.png` |
| 05 | `05_sail_mass_tradeoff.py` | Solar radiation pressure, characteristic acceleration, film vs boom mass | `figures/05_sail_tradeoff.png` |
| 06 | `06_square_sail_frames.py` | Square sail: corner vs edge attachment, with and without torque | `figures/06_square_sail_frames.png` |
| 07 | `07_sail_configurations.py` | Triangle to octagon, corner vs edge attachment | `figures/07_configurations.png` |
| 08 | `08_petal_sail.py` | Custom domain: four-petal sail with cut-outs | `figures/08_petal_sail.png` |

Each script is a runnable Python file with `# %%` cells. Figures are written to `figures/`.

## Library (`sailtopo/`)

* `topopt.py`: `Mesh` (node and element selection), `Problem` (supports, load cases,
  FE solve), `optimize` (SIMP, filters, OC, passive regions, symmetry), plotting.
* `configs.py`: `sail_frame(...)` builds polygonal sail domains with hub, pads or rim,
  and tension, torque and shear load cases.
* `sail.py`: solar radiation pressure, characteristic acceleration, lightness number,
  membrane and boom mass budget.

## Running

```
python -m venv .venv
.venv\Scripts\activate        # Windows; source .venv/bin/activate elsewhere
pip install -r requirements.txt
python studies/00_check_setup.py
python studies/07_sail_configurations.py
```

## Limitations

The model is in-plane, linear and compliance-only. It does not include:

1. Buckling of slender compression members, the main sizing driver for sail booms.
   The corner-attached designs are mostly compression struts and would look worse
   with buckling included.
2. Out-of-plane solar radiation pressure, frame bending and membrane billowing.
3. Thermal gradients and expansion mismatch between film and booms.
4. Natural frequency limits for attitude control.
5. Membrane stiffness and wrinkling.
6. Deployment: a real structure must fold or roll.

Designs still contain intermediate (grey) densities; they are concepts, not
manufacturable parts. The specific stiffness values are a ranking in mesh units,
not physical masses.

## Further work

* A linear buckling constraint (geometric stiffness, eigenvalue sensitivities), with
  MMA replacing OC to handle several constraints.
* Plate or shell elements for out-of-plane loading.
* Heaviside projection for crisp, manufacturable boundaries.
* Checking the best designs in a full FE package (Abaqus or ANSYS).

## References

* Bendsøe & Sigmund, *Topology Optimization: Theory, Methods and Applications*, Springer, 2003.
* Sigmund (2001), "A 99 line topology optimization code written in Matlab", *SMO* 21.
* Andreassen et al. (2011), "Efficient topology optimization in MATLAB using 88 lines of code", *SMO* 43.
* Bruns & Tortorelli (2001); Bourdin (2001): density filtering.
* Svanberg (1987), "The method of moving asymptotes", *IJNME* 24.
* McInnes, *Solar Sailing: Technology, Dynamics and Mission Applications*, Springer, 2004.
* Fu, Sperber & Eke (2016), "Solar sail technology: a state of the art review", *Progress in Aerospace Sciences*.
