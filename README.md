# Geometry and Dynamics of Nollet's Double Cone

📄 **Read the documents (PDF): [original study](nollet-double-cone.pdf) · [extended study](nollet-double-cone-extended.pdf)**

**Why does a double cone seem to roll uphill on divergent rails?**

Nollet's double cone is a classic demonstration: placed on two rails that diverge and rise, the cone rolls towards the higher end. Gravity is not being defied. As the rails separate, the contact points move to thinner sections of the cone, so its centre of mass actually goes down while it moves up the rails.

## Documents

### 1. `nollet-double-cone.pdf`: the double cone on straight rails

- Exact contact geometry and trajectory of the centre of mass. For a conical body the trajectory is a straight line, and the constant-height condition is $\tan\theta = \tan\beta \tan\alpha$.
- Condition of motion and the constant-potential regime.
- Ideal rolling without slipping.
- Formulation with Lagrange multipliers.
- Hamiltonian formulation and phase space.
- Kinematic model of small lateral deviations.

### 2. `nollet-double-cone-extended.pdf`: extended theoretical study

Includes the previous model and extends it to:

- A symmetric body of revolution with an **arbitrary profile** $r(y) = f(|y|)$, with a local criterion for ascent and descent.
- Classification of the profiles. For smooth, strictly concave half-profiles there is **at most one stationary height point, and it is a maximum**.
- The **inverse problem**: designing the profile from a desired motion.
- The mass distribution and inertia tensor of a general profile.
- A full **three-dimensional contact formulation**, with stability, perturbations and bifurcations.
- Transitions between rolling, slipping and loss of contact.

> This is theoretical work: no experimental data is presented, and the 3D formulation is a general framework rather than a closed numerical solution for every profile.

## Repository structure

| Path | Content |
|---|---|
| `nollet-double-cone.pdf` | Original study (in Catalan) |
| `nollet-double-cone-extended.pdf` | Extended study (in Catalan) |
| `original/main.tex` | LaTeX source of the original study |
| `extended/main.tex` | LaTeX source of the extended study |
| `extended/estabilitat_3d.py` | Variational matrix of the symmetric branch with two adhering contacts (Section 13.4), with the nonlinear check (Python 3, `numpy`, `scipy`) |

## Building the PDFs

The introductory figure (credit: E. Cortés and D. Cortés-Poza, 2011, cited in the documents) is not included in this repository because it is copyrighted. To compile the sources, either place a figure at `figures/doble_con_nollet.png` inside `original/` or `extended/`, or comment out the `\includegraphics` line of that figure.

From `original/` or `extended/`:

```bash
pdflatex main.tex
pdflatex main.tex
```

## Author

Cesc Barrera Serra. Both documents include a statement on authorship and the use of AI tools.
