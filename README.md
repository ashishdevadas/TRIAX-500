# TRIAX-500: Stiff 3-axis parallel positioner for remote handling and precision work

**TRIAX-500** is a 3-DOF translational parallel robot (Orthoglide-type, 3-PRPaR) designed for **remote handling in radioactive areas** (hot cells, accelerator target areas, fusion maintenance) and **precision positioning** (assembly, inspection, light machining).

It covers a **500 mm cube** with **0.051 mm deflection under 10 N**, κ ≤ 6.49 everywhere, and has **no motor, cable or electronics on any moving link**.

<p align="center">
  <img src="media/animations/cad_animation.gif" width="640" alt="TRIAX-500 tracing the edges of its 500 mm workspace">
</p>

**Origin:** this began as my DESRO design project (M1 CORO, École Centrale de Nantes, 2026-27, supervised by Prof. Stéphane Caro). The application study and roadmap below take it further, towards a deployable machine.
Author: **Ashish Devadas**

---

## Why this architecture fits radioactive and precision environments

| Property of TRIAX-500 | Why it matters |
|---|---|
| All 3 motors fixed on the frame; legs, joints and platform are passive metal parts | Motors and electronics can sit behind shielding or outside the high-dose zone. Passive steel parts tolerate radiation far better than electronics |
| No cables on moving links | Nothing to snag, wear or trap contamination; simpler decontamination |
| Pure translation, isotropic at home (κ = 1), orthogonal axes | Behaves like an X-Y-Z machine: intuitive for teleoperation with a master arm or joystick |
| 0.051 mm deflection under 10 N anywhere in a 500 mm cube | Precise tool or gripper placement under contact forces |
| Accuracy limited by repeatable geometric errors (Monte Carlo) | Can be corrected by calibration instead of very tight machining |
| Frame of three orthogonal linear axes | Built from standard machine-tool parts (ball screws, profile rails) |

**Example uses**
- **CERN / accelerator facilities:** handling activated samples or target components in a hot cell; positioning sensors or tools for inspection in high-radiation areas.
- **ITER / fusion:** a bench-scale positioner for hot-cell work on activated components.
- **Swiss precision industry:** small-part assembly, inspection and light machining, where a stiff, compact parallel kinematic machine replaces a serial Cartesian table.

**Limits (honest scope):** this is a validated *design*, not a built machine. Nothing is radiation-qualified yet. Deployment would need radiation-tolerant motors and encoders (or motors moved behind shielding with long drive shafts), radiation-resistant lubricants and seals, and a decontamination-friendly surface finish. These are listed in the roadmap.

## Specification

| Requirement | Target | Achieved |
|---|---|---|
| Regular workspace | 500 mm cube | 500 mm cube, singularity-free |
| Inverse condition number | > 0.1 (κ ≤ 10) | κmax = **6.49** |
| Compactness | as small as possible | 1169 mm kinematic size |
| Stiffness | 10 N in any direction → < 0.1 mm | **0.051 mm** worst case |

## Engineering highlights

The Orthoglide architecture comes from Wenger and Chablat [1, 2]. I kept their kinematics and added five things that change the final machine:

| # | Contribution | Result | Effect on the design |
|---|---|---|---|
| 1 | Rail-collision constraint inside the optimisation | Kinematic optimum (L = 580 mm) makes the platform hit its rails | L = 670 mm |
| 2 | Five architectures optimised and compared under identical rules | Only the Orthoglide passes all four requirements | Architecture choice |
| 3 | Rail-tilt family dᵢ(ψ), Orthoglide as one member | Tilting halves κmax but saves < 2 % size | Kept orthogonal rails |
| 4 | Monte Carlo tolerance analysis | Rail angle error causes ~90 % of position error | Calibration over tight tolerances |
| 5 | Stiffness chain: Jacobian → VJM → solid FEA | Jacobian model 4× optimistic; first bracket failed (0.103 mm) | Twin rails, 7204 joint bearings, new bracket |

## Final design

<p align="center"><img src="media/figures/f9_views.png" width="720" alt="Front, side, top and isometric views"></p>

<p align="center"><img src="media/figures/f10_workspace.png" width="720" alt="Workspace cube inside the machine"></p>

| Item | Value |
|---|---|
| Architecture | 3-PRPaR, orthogonal rails |
| Leg length | 670 mm, 2 × Ø25×2 steel tubes per leg |
| Slider stroke / rail length | 619 mm / 829 mm |
| Axes | 2 rails (size 20) per axis, Ø20 lead 20 ball screw, 750 W servo |
| Revolute joints | 7204 angular-contact pair, 70 mm spread |
| κmax | 6.49 |
| Worst deflection at 10 N | 0.051 mm |
| Accuracy before calibration | 0.44 mm worst, 0.08 mm average (95th pct) |
| Minimum clearance (27 poses) | 20 mm |
| Overall size | 1735 mm cube incl. platform sweep |

General arrangement drawing: [`cad/GA_drawing_A3.pdf`](cad/GA_drawing_A3.pdf)

## Results

### Architecture comparison
<img src="media/figures/f7_architectures.png" width="720">

| Architecture | Side [mm] | κmax / κmean | δ [mm] |
|---|---|---|---|
| **Orthoglide** | 1169 | 6.49 / 1.84 | 0.022 pass |
| Linear Delta | 1223 | 5.50 / 3.00 | 0.002 pass |
| Delta (rotary) | 1126 | 6.38 / 1.91 | 0.350 fail |
| Tripteron | 908 | 1.00 / 1.00 | 0.389 fail |
| 3-UPU | 1275 | 9.86 / 7.66 | 0.023 pass |

### Design optimisation
<img src="media/figures/f1_design_space.png" width="480"> <img src="media/figures/f2_maps.png" width="720">

### Pareto front (size, isotropy, stiffness)
<img src="media/figures/f3_pareto.png" width="720">

### Stiffness (VJM)
<img src="media/figures/f5_stiffness.png" width="720">

### Tolerance analysis (Monte Carlo)
<img src="media/figures/f4_mc.png" width="480">

### Rail orientation study
<img src="media/figures/f6_rail_angle.png" width="480">

### FEA of the slider bracket
<img src="media/figures/f8_bracket_fea.png" width="720">

## Animations

| Kinematic model (MATLAB) | Full CAD model |
|---|---|
| <img src="media/animations/matlab_kinematic_animation.gif" width="380"> | <img src="media/animations/cad_animation.gif" width="380"> |

Full-quality videos: [`media/animations/`](media/animations)

## Roadmap

- [x] Kinematics, optimisation, stiffness (VJM), tolerance analysis
- [x] Parametric CAD, collision check over 27 poses, FEA of the critical part
- [ ] Geometric calibration procedure (target: 0.44 mm down to ~0.05 mm)
- [ ] ROS 2 + MoveIt / Gazebo model with teleoperation from a joystick or master arm
- [ ] Radiation-aware version: shielded actuators, rad-tolerant sensors, material and lubricant selection
- [ ] Full-assembly FEA (legs + joints + frame) and modal analysis
- [ ] Desktop-scale 3D-printed prototype to validate kinematics and calibration

## Repository structure

```
report/      Full design report (Word + PDF)
matlab/      Kinematics, optimisation, stiffness, Monte Carlo, rail-tilt, architecture comparison
cad/         Parametric CAD (CadQuery), views, animation, GA drawing
cad/step/    STEP assemblies at centre, worst corner and far corner
fea/         Solid FEA of the slider bracket (scikit-fem)
media/       Figures and animations
```

## How to run

**MATLAB** (R2022b or later, no extra toolboxes needed):
```matlab
cd matlab
run_all      % runs all five modules, writes SUMMARY.txt
```

**Python** (CAD and FEA):
```bash
pip install -r requirements.txt
cd cad
python desro_cad.py      # builds the model, collision check, STEP export
python cad_views.py      # standard views + GA drawing
python animate.py        # CAD animation (needs ffmpeg)
cd ../fea
python fea_bracket.py    # bracket FEA
```

The STEP files open in FreeCAD, SolidWorks, CATIA, Fusion 360 or any STEP viewer.

## References

1. P. Wenger, D. Chablat, *Kinematic analysis of a new parallel machine tool: the Orthoglide*, Advances in Robot Kinematics, Springer, 2000.
2. D. Chablat, P. Wenger, *Architecture optimization of a 3-DOF translational parallel mechanism for machining applications, the Orthoglide*, IEEE Trans. Robotics and Automation 19(3), 403-410, 2003.
3. R. Clavel, *DELTA, a fast robot with parallel geometry*, 18th ISIR, 91-100, 1988.
4. C. Gosselin, X. Kong, S. Foucault, I. Bonev, *A fully decoupled 3-DOF translational parallel mechanism*, PKM 2004, Chemnitz, 595-610.
5. L.-W. Tsai, *Kinematics of a three-DOF platform with three extensible limbs*, Recent Advances in Robot Kinematics, Springer, 1996.
6. A. Pashkevich, D. Chablat, P. Wenger, *Stiffness analysis of overconstrained parallel manipulators*, Mechanism and Machine Theory 44, 2009.
