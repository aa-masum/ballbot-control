# Ballbot control: PID vs LQR vs MPC (MATLAB simulation)

Control of a ball-balancing robot (ballbot) in one plane (x–z). A cascade **PID**, an **LQR** and an **MPC** are compared
under torque saturation, sensor noise, delay and parameter uncertainty. Everything is MATLAB.

![Animation: PID vs LQR vs MPC moving the ball 1 m](results/ballbot_tracking.gif)

*The three controllers move the ball 1 m with torque ≤ 6 N·m and tilt ≲ 10°. (Regenerate with `MAKE_GIF = true` in `matlab/ballbot_step1.m`.)*

## Model
Euler–Lagrange model with state `X = [ψ, φ, ψ̇, φ̇]` (ball angle, body tilt and their rates) and input `τ` (omniwheel torque):

`M(q) q̈ + h(q, q̇) = Q`

- The 3D robot is treated as two identical planes, so one plane is simulated.
- The linearised model has an open-loop unstable pole at about +6.1 rad/s (it falls in roughly 0.5 s without control).
- Parameters are "Rezero-like" values (ball 2.29 kg, r = 0.125 m; body 11 kg, COM height 0.30 m, inertia 0.60 kg·m²).
  Friction coefficients (0.01) are assumed. **Check the parameter source before citing results.**

## Controllers
| Controller | Notes |
|---|---|
| PID (cascade) | outer ball-position loop → tilt reference (clipped), inner tilt PD |
| LQR | state feedback on the error, weights chosen by grid search |
| MPC | 0.6 s horizon (N = 60, Ts = 10 ms), condensed QP, torque limit as a hard box constraint, tilt limit as a soft penalty. Uses a built-in projected-Newton solver, so no `quadprog` / Optimization Toolbox is needed |

**Tuning.** All controllers were tuned on the same task with the same gain cap (|K_tilt| ≤ 100), so none wins by using unrealistically high gains.
The gains in the scripts are the result of an offline grid search (cost = settling time + 0.05 × overshoot, plus a penalty if peak tilt exceeds ~10.6°).
Searched values: cascade PID kp ∈ {60, 90}, kd ∈ {8, 12.4}, outer gains 0.1–0.6; LQR ψ-weight ∈ {1…100}, tilt weight ∈ {300, 1000, 3000}, R ∈ {1, 0.5, 0.3};
MPC ψ-weight ∈ {1…300}, tilt weight ∈ {1000, 3000}, R = 1. The grids are small, so a finer search could narrow the gaps.

## Results

**1. Disturbance rejection (9 N·s and 9.9 N·s pushes, 5° initial tilt).** PID, LQR and MPC are practically equal.
The largest survivable push is the same for all three (10 N·s) and is set by the ±6 N·m torque limit, not by the controller.

![tuned comparison](results/ballbot_tuned_comparison.png)

**2. Tracking a 1 m step with a ~10° tilt limit.**

| Controller | time to 90% | overshoot | settling (5 cm) | peak tilt |
|---|---|---|---|---|
| PID (cascade) | 2.93 s | 0.0% | 3.49 s | 10.4° |
| LQR | 2.57 s | 1.3% | 2.91 s | 9.1° |
| MPC | 1.83 s | 0.8% | 2.04 s | 10.2° |

With ±20% random parameter uncertainty (30 runs, controllers designed on the nominal model):
PID 97% success / 4.21 s settling, LQR 100% / 2.92 s, MPC 100% / 2.07 s.

![tracking](results/ballbot_tracking.png)

**3. Sensor noise and delay (no pushes).** All three stay balanced up to 20 ms measurement delay and 3× the base noise level;
none survives 60 ms. Near the limit (40 ms) MPC produces much less torque chatter.
Success-rate differences there come from only 5 random seeds and are not statistically solid.

![robustness](results/ballbot_robustness.png)

## Limitations
- Simulation only; planar model; assumed friction; no omniwheel slip or contact model.
- The MPC tilt constraint is soft (peak tilt can exceed 10° slightly, up to 11.1° under uncertainty).
- In the push test the "PID" is state feedback with gains scaled from LQR; the cascade PID is used for tracking.
- Few seeds and small tuning grids; read the noise/delay success rates as indicative only.

## Run it (MATLAB R2018b or newer; Control System Toolbox for `lqr` only)
| Script | What it does |
|---|---|
| `matlab/ballbot_matlab.m` | nonlinear model, PID / LQR / MPC with pushes, plots, animation |
| `matlab/ballbot_robust.m` | sensor noise, delay, and largest survivable push |
| `matlab/ballbot_step1.m` | constrained tracking, parameter-uncertainty Monte Carlo, optional GIF export |

Open a script and press Run. `ballbot_robust.m` and `ballbot_step1.m` run many simulations and can take a few minutes.

**Verification note.** `ballbot_matlab.m` and `ballbot_robust.m` were run in MATLAB R2022b and matched an independent implementation of the same
model and algorithms. The tracking and Monte Carlo numbers above come from that independent implementation; `ballbot_step1.m` should reproduce them
up to random-number differences, but this has not yet been confirmed in MATLAB.

## Credits
Inspired by a LinkedIn post on ballbot control with PID, LQR and MPC in MATLAB by Muhammad M. This repository is an independent implementation;
the numbers here are from my own simulations and are not taken from that post.

## License
MIT
