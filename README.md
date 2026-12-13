# Model-Based Intelligent Adaptive Cruise Control

**MATLAB · Simulink · MPC · C**

A software-based Adaptive Cruise Control (ACC) system. It simulates a **77 GHz FMCW radar**, turns the raw radar samples into distance and speed with an **FFT/Doppler** pipeline, cleans them with a **Kalman filter**, and drives the car with a **constrained Model Predictive Controller** (compared against a PID baseline). The controller is then ported to **C** and verified step by step against the MATLAB model.

## Block diagram

```mermaid
flowchart LR
    A[Lead vehicle<br/>+ cut-in car] -->|echo| B[77 GHz FMCW radar<br/>256 samples x 128 chirps]
    B --> C[2D FFT<br/>range + Doppler]
    C --> D[Detection<br/>nearest target + interpolation]
    D -->|range, rel. speed| E[Kalman filter<br/>gap, rel. speed]
    E --> F[Mode logic<br/>speed / spacing]
    F --> G[Constrained MPC<br/>3 s horizon, QP]
    G -->|accel command| H[Vehicle model<br/>actuator lag 0.5 s]
    H -->|ego speed, accel| E
    H -->|ego motion| A
```

Everything runs once every **50 ms** (20 Hz). The vehicle itself is simulated in 5 ms sub-steps so it behaves like a continuous plant.

## Key design numbers

| Block | Parameter | Value | Why |
|---|---|---|---|
| Driver settings | Set speed | 20 m/s (72 km/h) | From the spec |
| | Time headway | 1.5 s (+ 5 m standstill gap) | Gap = 5 + 1.5 × speed, so 35 m at 20 m/s |
| | Sample time | 50 ms | Matches the radar frame rate |
| Radar | Carrier frequency | 77 GHz (λ ≈ 3.9 mm) | Automotive radar band |
| | Chirp bandwidth | 150 MHz | Range resolution c/2B = **1 m** |
| | Samples × chirps | 256 × 128 | Velocity resolution λ/(2·N·Tc) ≈ **0.6 m/s** |
| | Chirp time | 25.6 µs | Max unambiguous velocity λ/(4Tc) ≈ ±38 m/s |
| | Detection range | 150 m | Long-range ACC radar |
| Vehicle | Actuator lag | 0.5 s (first order) | Engine and brakes don't respond instantly |
| | Accel limits | −3 to +2 m/s² | Comfort and safety |
| | Jerk limit | 3 m/s³ (0.15 m/s² per step) | Passenger comfort |
| MPC | Prediction / control horizon | 60 steps (3 s) / 10 moves | Covers a full braking manoeuvre |
| | Hard constraints | accel, jerk, speed ≤ 20.5 m/s, gap ≥ 4 m | Handled inside the optimisation |
| Kalman | States | gap, relative speed | Ego acceleration is a known input |

## How each block works

### 1. FMCW radar (`radar_frame.m`)

The radar sends a **chirp**: a signal whose frequency rises linearly by B = 150 MHz over Tc = 25.6 µs. The echo returns after τ = 2R/c. Mixing the echo with the transmitted chirp gives a **beat frequency** proportional to range:

```
f_b = 2·S·R / c      (S = B/Tc is the chirp slope)
```

Between chirps, a moving target shifts the beat signal's phase by 4π·v·Tc/λ. That phase rotation is the **Doppler** frequency f_d = 2v/λ.

A real car is not a single point, so each car is modelled as 3 reflectors (bumper, number plate, wheels) with randomly fluctuating echoes. Receiver noise is added on top. This makes the raw measurements realistically noisy: about 0.46 m range error RMS.

### 2. FFT / Doppler processing (`range_doppler_map.m`, `radar_detect.m`)

1. A **range FFT** along each chirp (fast time) turns each beat frequency into a range bin of 1 m.
2. A **Doppler FFT** across the 128 chirps (slow time) turns each phase rotation into a velocity bin of 0.6 m/s.
3. A **Hann window** before each FFT cuts the sidelobes (spectral leakage) to about −31 dB.
4. **Detection:** a cell counts as a target if it is above max(25 × median power, strongest peak − 25 dB). This is a simplified CFAR, and the second term rejects window sidelobes. The **nearest** peak is taken as the in-lane target.
5. **Parabolic interpolation** on the three cells around the peak gives sub-bin accuracy.

Figure 1 shows a range-Doppler map at t = 71 s. The cut-in car is at 16 m, closing at 3.6 m/s. The original lead car is at 57 m, pulling away at 6 m/s. The detector correctly picks the nearer one.

### 3. Kalman filter (`kalman_init.m`, `kalman_step.m`)

```
State   x = [gap d ; relative speed vr]
Predict x = F x + G a_ego,  F = [1 Ts; 0 1],  G = [-Ts²/2; -Ts]
        P = F P Fᵀ + Q      (Q: lead car's unknown acceleration, σ = 1.5 m/s²)
Update  K = P (P + R)⁻¹,  x = x + K (z − x),  P = (I − K) P      (H = I)
```

- **Gating:** if a new measurement is more than 8 m from the prediction, a different car has appeared (a cut-in), so the track restarts from that measurement.
- **Missed detections:** the filter coasts on its prediction for up to 5 frames, then drops the track.
- **Result:** range error falls from **0.46 m (raw radar) to 0.09 m**, and velocity error from **0.14 to 0.09 m/s**.

### 4. Mode logic (`mode_logic.m`)

- **Speed mode:** no car ahead, so cruise at the set speed.
- **Spacing mode:** a car ahead is close enough that we must react. It engages when

  ```
  gap < desired gap + closing_speed² / (2 × 1.5 m/s²) + 10 m
  ```

  That is, the desired gap, plus the distance needed to match speeds with comfortable braking, plus a margin.
- It switches back with 15 m of **hysteresis** so it doesn't chatter.
- A car that is faster than our set speed is ignored: we simply cruise.

### 5. Constrained MPC (`mpc_init.m`, `mpc_step.m`, `hildreth.m`)

Every 50 ms the MPC:

1. **Predicts** 3 s ahead with the model below, assuming the lead car keeps its speed:

   ```
   d(k+1) = d + Ts(vL − v) − Ts²/2·a
   v(k+1) = v + Ts·a
   a(k+1) = a + Ts/τ·(u − a)
   ```

   The prediction is split into a **free response** (what happens if we command zero) plus a **forced response** G·U. G depends only on the model, so it is computed once in `mpc_init`.

2. **Optimises** 10 future acceleration moves U to minimise:

   ```
   Spacing mode:  Σ 1.0·(gap − desired)² + 3.0·(v − vL)² + 0.5·u² + 30·Δu²
   Speed mode:    Σ 1.0·(v − v_set)²                    + 0.5·u² + 30·Δu²
   ```

3. **Subject to** these limits: −3 ≤ u ≤ 2, |Δu| ≤ 0.15, predicted speed ≤ 20.5 m/s, predicted gap ≥ 4 m.

4. Applies **only the first move**, then repeats next step with fresh measurements (the **receding horizon**).

**The QP solver.** Linear model + quadratic cost + linear limits makes this a Quadratic Program (QP). I solve it with **Hildreth's method** (dual coordinate ascent, from Liuping Wang's MPC textbook). It needs no toolbox, has a bounded run time and ports directly to C.

- If the unconstrained optimum already satisfies every limit, the solver is skipped entirely. That happens in 75% of steps.
- When it runs, the median is 17 iterations.
- It only hits its 300-iteration cap during the cut-in, when the jerk limit and the gap limit conflict. Even then the output is clipped to the safe acceleration range.

### 6. PID baseline (`pid_step.m`)

Two loops, as in a classic ACC:

- Speed loop: PI on (v_set − v).
- Spacing loop: PD on the gap error and relative speed, plus a small integral term.

The **lower** of the two demands wins. The output is then saturated and jerk-limited, with **anti-windup** (integration stops while the output is saturated).

## Test scenario: one 85-second drive

| Time | Event | What it tests |
|---|---|---|
| 0 s | Ego at 20 m/s; slower car (15 m/s) 180 m ahead, beyond radar range | Speed mode |
| ~6 s | Radar detects the car at 150 m | Detection, track start |
| ~25 s | ACC switches to spacing mode and slows to 15 m/s | Transient response |
| 30–38 s | 5% uphill (an unknown disturbance) | **Disturbance rejection** |
| 40 s | Lead brakes hard at −3 m/s² down to 5 m/s | Constraint handling, safety |
| 55 s | Lead speeds up to 25 m/s, faster than our set speed | Return to speed mode |
| 70 s | A car cuts in 20 m ahead at 16 m/s | Target switch, emergency-like braking |

## Results

![MPC vs PID](results/fig2_mpc_vs_pid.png)

| Metric | MPC | PID | Better |
|---|---|---|---|
| Minimum gap | **12.6 m** | 10.8 m | MPC keeps more distance |
| Minimum time-to-collision | **3.74 s** | 3.53 s | MPC |
| Peak braking | **−2.82 m/s²** | −2.98 m/s² | MPC brakes earlier and less hard |
| Highest speed (limit 20 m/s) | **20.01 m/s** | 20.28 m/s | Only MPC respects the speed limit |
| RMS jerk | **0.48 m/s³** | 0.49 m/s³ | Similar comfort |
| Steady following error (47–55 s) | **0.11 m** | 1.62 m | MPC |
| Worst gap error on the hill | **1.5 m** | 3.9 m | MPC rejects the disturbance better |

**Why MPC wins:** it sees the limits ahead of time. It starts braking earlier and more gently, it never overshoots the set speed, and it handles the minimum gap as a constraint instead of reacting after the error has grown. PID only reacts to the current error, and its limits are applied afterwards by clipping.

| Estimation | Raw radar | Kalman filter |
|---|---|---|
| Range error (RMS) | 0.46 m | **0.09 m** |
| Relative-velocity error (RMS) | 0.14 m/s | **0.09 m/s** |

![Range-Doppler map](results/fig1_range_doppler.png)
![Kalman filter](results/fig3_kalman.png)

> The figures and numbers above come from the reference run in `tools/python_reference`, which mirrors the MATLAB code line for line. MATLAB uses a different random-number generator, so its numbers will differ slightly. Run `main_acc.m` to regenerate everything in MATLAB.

## MATLAB-to-C verification (software-in-the-loop)

The C code (`c/acc_controller.c`) re-implements the Kalman filter, mode logic, MPC with the Hildreth solver, and PID. It uses fixed-size arrays and no dynamic memory, so it suits a microcontroller.

**Back-to-back test:**

1. `main_acc.m` exports every controller input from the simulation (radar detection, range, velocity, ego speed, ego acceleration), together with MATLAB's outputs.
2. The C harness `acc_sil` replays the same inputs through the C controller.
3. `verify_c_vs_matlab.m` compares the two, step by step.

| Controller | Max command difference | Max gap-estimate difference | Mode mismatches | Result |
|---|---|---|---|---|
| MPC | 3.6 × 10⁻¹⁵ m/s² | 1.4 × 10⁻¹⁴ m | 0 / 1700 | PASS (tolerance 10⁻⁹) |
| PID | 7.2 × 10⁻¹⁶ m/s² | 3.6 × 10⁻¹⁵ m | 0 / 1700 | PASS |

The differences are at the level of floating-point rounding. Execution time is **0.014 ms per MPC step** on a laptop, far inside the 50 ms budget.

## How to run

### MATLAB

```matlab
cd matlab
main_acc        
```

### C code and verification

```bash
cd c
make                # or: gcc -O2 -std=c99 -o acc_sil acc_controller.c main.c -lm
make test           # runs the C controller on the MATLAB test vectors
```

Then in MATLAB: `cd matlab; verify_c_vs_matlab`

### Simulink

`matlab/acc_controller_simulink.m` is a single entry-point function (Kalman, mode logic and MPC, with persistent state). It is written for a **MATLAB Function block**:

1. Create a new model. Set the solver to **Fixed-step, discrete, 0.05 s**.
2. Add a **MATLAB Function** block with this code:
   `function [u,d_hat,vr_hat,mode] = f(det,zR,zV,v_meas,a_meas)` followed by `[u,d_hat,vr_hat,mode] = acc_controller_simulink(det,zR,zV,v_meas,a_meas);`
3. Feed the inputs from `results/test_vectors_mpc.csv` using **From Workspace** blocks (columns 2 to 6, with column 1 as time). Log `u` with **To Workspace**.
4. Compare the logged `u` with column 7 of the CSV. It should match MATLAB.
5. With Embedded Coder you can then right-click the block and choose **C/C++ Code → Build This Subsystem** to auto-generate C.

### Without MATLAB

```bash
cd tools/python_reference
python make_results.py     # same simulation, figures and test vectors
python verify_c.py         # checks the C output against the test vectors
```

---

## File map

```
matlab/
  main_acc.m                 run everything
  acc_params.m               every number in one place
  radar_frame.m              77 GHz FMCW beat-signal simulation
  range_doppler_map.m        windowed 2D FFT
  radar_detect.m             nearest-target detection + interpolation
  kalman_init.m, kalman_step.m
  mode_logic.m               speed / spacing switching
  mpc_model_step.m           3-state prediction model
  mpc_init.m, mpc_step.m     constrained MPC
  hildreth.m                 QP solver
  pid_init.m, pid_step.m     PID baseline
  scenario_step.m            lead and cut-in vehicles
  road_grade_accel.m         5 % hill disturbance
  run_sim.m                  closed-loop simulation
  compute_metrics.m, plot_results.m
  export_test_vectors.m, verify_c_vs_matlab.m
  acc_controller_simulink.m  MATLAB Function block entry point
c/
  acc_controller.h/.c        C controller (Kalman + mode + MPC + PID)
  main.c                     software-in-the-loop harness
  Makefile
results/                     figures, metrics, test vectors, C outputs
tools/python_reference/      NumPy twin used to cross-check results
```

## Assumptions and limitations

- Straight single lane; the nearest radar target is assumed to be in our lane.
- Radar: three reflectors per car and Gaussian noise. No clutter, guardrails or multipath.
- The MPC assumes the lead car keeps constant speed over the 3 s horizon. Feedback corrects this every 50 ms.
- The vehicle model is longitudinal only, with first-order actuator lag. No tyre slip, gear shifts or aerodynamic drag.
