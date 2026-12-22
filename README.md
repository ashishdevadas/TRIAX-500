# TRIAX-500: Stiff 3-axis parallel positioner for remote handling and precision work

**TRIAX-500** is a 3-DOF translational parallel robot (Orthoglide-type, 3-PRPaR) designed for **remote handling in radioactive areas** (hot cells, accelerator target areas, fusion maintenance) and **precision positioning** (assembly, inspection, light machining).

It covers a **500 mm cube** with **0.056 mm deflection under 10 N**, κ ≤ 6.49 everywhere, and has **no motor, cable or electronics on any moving link**.

<p align="center">
  <img src="media/animations/triax500_simulation.gif" width="900" alt="TRIAX-500 duty-cycle simulation: CAD motion with live condition number, deflection, motor torque and clearance">
</p>
<p align="center"><sub>Duty-cycle simulation along all 12 edges of the workspace (0.5 m/s, 5 m/s², 3 kg payload). Every frame: κ, VJM deflection, inverse dynamics, and clearance between all CAD bodies. <a href="media/animations/triax500_simulation.mp4">Full-quality video</a></sub></p>

**Origin:** this began as my DESRO design project (M1 CORO, École Centrale de Nantes, 2026-27, supervised by Prof. Stéphane Caro). The application study and roadmap below take it further, towards a deployable machine.
Author: **Ashish Devadas**

---

## Why this architecture fits radioactive and precision environments

| Property of TRIAX-500 | Why it matters |
|---|---|
| All 3 motors fixed on the frame; legs, joints and platform are passive metal parts | Motors and electronics can sit behind shielding or outside the high-dose zone. Passive steel parts tolerate radiation far better than electronics |
| No cables on moving links | Nothing to snag, wear or trap contamination; simpler decontamination |
| Pure translation, isotropic at home (κ = 1), orthogonal axes | Behaves like an X-Y-Z machine: intuitive for teleoperation with a master arm or joystick |
| 0.056 mm deflection under 10 N anywhere in a 500 mm cube | Precise tool or gripper placement under contact forces |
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
| Stiffness | 10 N in any direction → < 0.1 mm | **0.056 mm** worst case |
| Motors (duty cycle) | within servo rating | peak **1.67 N·m** of 2.39 N·m rated |

## Engineering highlights

The Orthoglide architecture comes from Wenger and Chablat [1, 2]. I kept their kinematics and added six things that change the final machine:

| # | Contribution | Result | Effect on the design |
|---|---|---|---|
| 1 | Rail-collision constraint inside the optimisation | Kinematic optimum (L = 580 mm) makes the platform hit its rails | L = 670 mm |
| 2 | Five architectures optimised and compared under identical rules | Only the Orthoglide passes all four requirements | Architecture choice |
| 3 | Rail-tilt family dᵢ(ψ), Orthoglide as one member | Tilting halves κmax but saves < 2 % size | Kept orthogonal rails |
| 4 | Monte Carlo tolerance analysis | Rail angle error causes ~90 % of position error | Calibration over tight tolerances |
| 5 | Stiffness chain: Jacobian → VJM → solid FEA | Jacobian model 4× optimistic; first bracket failed (0.103 mm) | Twin rails, 7204 joint bearings, new bracket |
| 6 | Duty-cycle simulation: inverse dynamics, clearance every frame, stiffness ellipsoids, modal analysis | The stiff bracket weighed 39 kg; peak torque 70 % of rated; lowest mode 27 Hz at one corner | Hollow aluminium bracket (7.8 kg); 750 W servo confirmed |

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
| Slider bracket | hollow aluminium box (EN AW-6082), 30 mm plate, 10 mm walls, 7.8 kg |
| Moving mass | 10.8 kg per slider, 6.2 kg platform (incl. 3 kg payload) |
| κmax | 6.49 |
| Worst deflection at 10 N | 0.056 mm |
| Peak / RMS motor torque | 1.67 / 0.63 N·m (rated 2.39 N·m) |
| Lowest natural frequency | 27 Hz at the worst corner, 60-140 Hz over most of the workspace |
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

The second shape passed but was a 39 kg block of steel. The final bracket keeps the same outside shape as a hollow aluminium box: 7.8 kg, robot deflection 0.051 → 0.056 mm.

### Motor torque vs servo limits
Inverse dynamics along the duty path, plus the worst velocity and acceleration directions at every point of a 7³ grid.
<img src="media/figures/f12_motor.png" width="760">

### Stiffness ellipsoids
Near the centre the robot is equally stiff in all directions (0.002 mm). Near the corner closest to the motors it becomes soft in one direction only (0.056 mm along a needle, 0.001 mm across).
<img src="media/figures/f13_ellipsoids.png" width="760">

### Natural frequencies
Platform modes from the VJM stiffness with lumped masses; leg tube, ball screw and bracket (solid FEA) checked separately. The 27 Hz platform mode at one corner is the dynamic limit.
<img src="media/figures/f14_modal.png" width="760">

## Animations

Duty-cycle simulation: see the top of this page ([MP4](media/animations/triax500_simulation.mp4)).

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
- [x] Duty-cycle dynamics, stiffness ellipsoids, modal analysis (lumped platform + bracket FEA)
- [ ] Frame design, included in the stiffness and modal models
- [ ] Desktop-scale 3D-printed prototype to validate kinematics and calibration

## Repository structure

```
report/      Full design report (Word + PDF)
matlab/      Kinematics, optimisation, stiffness, Monte Carlo, rail-tilt, architecture comparison
cad/         Parametric CAD (CadQuery), views, animation, GA drawing
cad/step/    STEP assemblies at centre, worst corner and far corner
fea/         Solid FEA of the slider bracket (scikit-fem)
sim/         Duty-cycle simulation, inverse dynamics, stiffness ellipsoids, modal analysis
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
cd ../sim
python sim_core.py       # checks the VJM port against MATLAB (0.0562 mm)
python sim_data.py       # per-frame data along the duty path
python analysis.py       # motor, ellipsoid and modal figures
python sim_video.py      # simulation video frames
```

The STEP files open in FreeCAD, SolidWorks, CATIA, Fusion 360 or any STEP viewer.

## References

1. P. Wenger, D. Chablat, *Kinematic analysis of a new parallel machine tool: the Orthoglide*, Advances in Robot Kinematics, Springer, 2000.
2. D. Chablat, P. Wenger, *Architecture optimization of a 3-DOF translational parallel mechanism for machining applications, the Orthoglide*, IEEE Trans. Robotics and Automation 19(3), 403-410, 2003.
3. R. Clavel, *DELTA, a fast robot with parallel geometry*, 18th ISIR, 91-100, 1988.
4. C. Gosselin, X. Kong, S. Foucault, I. Bonev, *A fully decoupled 3-DOF translational parallel mechanism*, PKM 2004, Chemnitz, 595-610.
5. L.-W. Tsai, *Kinematics of a three-DOF platform with three extensible limbs*, Recent Advances in Robot Kinematics, Springer, 1996.
6. A. Pashkevich, D. Chablat, P. Wenger, *Stiffness analysis of overconstrained parallel manipulators*, Mechanism and Machine Theory 44, 2009.
