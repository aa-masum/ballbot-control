# Ballbot control: PID vs LQR vs MPC (simulation)

Control of a ball-balancing robot (ballbot) in one plane (x–z), comparing a cascade **PID**, **LQR** and **MPC**
under torque saturation, sensor noise, delay and parameter uncertainty. MATLAB is the main implementation;
a Python port is included and was used to cross-check the numbers.

![tracking](results/ballbot_tracking.gif)

*The three controllers move the ball 1 m with torque ≤ 6 N·m and tilt ≈ ≤ 10°.*

## Model
Euler–Lagrange model with state `X = [ψ, φ, ψ̇, φ̇]` (ball angle, body tilt and their rates) and input `τ` (omniwheel torque):

`M(q) q̈ + h(q, q̇) = Q`

- The 3D robot is treated as two identical planes, so only one plane is simulated.
- The linearised model has an open-loop unstable pole at about +6.1 rad/s (it falls in roughly 0.5 s without control).
- Parameters are "Rezero-like" values (ball 2.29 kg, r = 0.125 m; body 11 kg, COM height 0.30 m, inertia 0.60 kg·m²).
  Friction coefficients (0.01) are assumed. **Check the parameter source before citing results.**

## Controllers
| Controller | Notes |
|---|---|
| PID (cascade) | outer ball-position loop → tilt reference (clipped), inner tilt PD |
| LQR | state feedback on the error, weights chosen by grid search |
| MPC | 0.6 s horizon (N = 60, Ts = 10 ms), condensed QP, torque limit as a hard box constraint, tilt limit as a soft penalty; own projected-Newton solver, so no `quadprog` needed |

All controllers were tuned on the same task with the same gain cap (|K_tilt| ≤ 100) so that no controller wins just by using absurdly high gains.

## Results (Python run; MATLAB scripts implement the same algorithms)

**1. Disturbance rejection (9 N·s and 9.9 N·s pushes, tilt 5° start).** PID, LQR and MPC are practically equal.
The largest survivable push is the same for all three (10 N·s) and is set by the ±6 N·m torque limit, not by the controller.

**2. Tracking a 1 m step with a ~10° tilt limit.**

| Controller | time to 90% | overshoot | settling (5 cm) | peak tilt |
|---|---|---|---|---|
| PID (cascade) | 2.93 s | 0.0% | 3.49 s | 10.4° |
| LQR | 2.57 s | 1.3% | 2.91 s | 9.1° |
| MPC | 1.83 s | 0.8% | 2.04 s | 10.2° |

With ±20% random parameter uncertainty (30 runs; controllers designed on the nominal model):
PID 97% success / 4.21 s settling, LQR 100% / 2.92 s, MPC 100% / 2.07 s.

**3. Sensor noise and delay (no pushes).** All three stay balanced up to 20 ms measurement delay and 3× the base noise level;
none survives 60 ms. Near the limit (40 ms) MPC produces much less torque chatter.
Differences in success rate there come from 5 random seeds and are not statistically solid.

![comparison](results/ballbot_tuned_comparison.png)

## Limitations
- Simulation only; planar model; assumed friction; no omniwheel slip or contact model.
- MPC tilt constraint is soft (peak tilt can exceed 10° slightly, up to 11.1° under uncertainty).
- "PID" gains for the regulation test are state-feedback gains scaled from LQR; the cascade PID is used for tracking.
- Seeds and parameter ranges are small; do not read the noise/delay success rates as precise.

## Run it
**MATLAB** (needs Control System Toolbox for `lqr` only). `ballbot_matlab.m` and `ballbot_robust.m` were run in MATLAB R2022b and matched the Python results; `ballbot_step1.m` has so far only been checked through its Python equivalent:
- `matlab/ballbot_matlab.m` – nonlinear model, PID/LQR/MPC with pushes
- `matlab/ballbot_robust.m` – noise, delay and push-size margin
- `matlab/ballbot_step1.m` – constrained tracking + parameter-uncertainty Monte Carlo

**Python** (`numpy scipy matplotlib pillow`):
```
cd python
python ballbot_sim.py          # model, LQR/PID, pushes
python final_compare.py        # tuned comparison plot
python step1.py                # cascade PID + tracking test
python step1d.py MPC 30 0.2    # Monte Carlo, 30 runs, +-20 %
python make_gif.py             # regenerates the animation
```

## Credits
Inspired by a LinkedIn post on ballbot control with PID, LQR and MPC in MATLAB by Muhammad M. This repository is an independent implementation;
the numbers here are from my own simulations and are not taken from that post.

## License
MIT
