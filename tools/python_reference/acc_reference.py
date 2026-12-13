import numpy as np

# ---------------------------------------------------------------- parameters
def acc_params():
    P = {}
    # timing and driver settings
    P['Ts'] = 0.05          # controller / radar frame period [s]
    P['v_set'] = 20.0       # driver set speed [m/s]
    P['T_h'] = 1.5          # time headway [s]
    P['d0'] = 5.0           # standstill gap [m]
    P['d_min'] = 4.0        # hard minimum gap constraint [m]
    # vehicle / actuator
    P['tau'] = 0.5          # powertrain + brake lag [s]
    P['a_min'] = -3.0       # max braking [m/s^2]
    P['a_max'] = 2.0        # max acceleration [m/s^2]
    P['du_max'] = 0.15      # max change of command per step -> 3 m/s^3 jerk
    # radar (77 GHz FMCW, complex IQ sampling)
    P['c'] = 3e8
    P['fc'] = 77e9
    P['lam'] = P['c'] / P['fc']
    P['B'] = 150e6           # chirp bandwidth -> 1 m range resolution
    P['Ns'] = 256            # samples per chirp
    P['fs'] = 10e6           # ADC sample rate
    P['Tc'] = P['Ns'] / P['fs']  # chirp duration 25.6 us
    P['S'] = P['B'] / P['Tc']    # chirp slope [Hz/s]
    P['Nc'] = 128            # chirps per frame
    P['R_det_max'] = 150.0   # detection range limit [m]
    P['noise_std'] = 0.5     # receiver noise per I/Q sample
    P['n_scat'] = 3          # reflectors per car
    P['scat_spacing'] = 0.6  # spacing of the reflectors along the car [m]
    P['scat_vel_std'] = 0.15 # velocity spread of the reflectors (vibration, wheels) [m/s]
    P['R_ref'] = 30.0        # range where echo amplitude = 1
    P['rel_thresh_db'] = -25.0   # ignore peaks 25 dB below strongest (sidelobes)
    P['cfar_factor'] = 25.0      # detection threshold = 25 x median power (~14 dB)
    # Kalman filter
    P['sig_a'] = 1.5         # lead-vehicle acceleration uncertainty [m/s^2]
    P['sig_R'] = 0.4         # radar range noise [m]
    P['sig_V'] = 0.15        # radar velocity noise [m/s]
    P['gate'] = 8.0          # innovation gate [m]; larger jump = new target
    P['max_miss'] = 5        # frames without detection before track is dropped
    # MPC
    P['Np'] = 60             # prediction horizon (3 s)
    P['Ncu'] = 10            # control horizon (moves optimised)
    P['con_step'] = 5        # check state constraints every 5 steps
    P['w_e'] = 1.0           # spacing error weight
    P['w_v'] = 3.0           # relative speed weight
    P['w_s'] = 1.0           # speed error weight (speed mode)
    P['w_u'] = 0.5           # acceleration effort weight
    P['w_du'] = 30.0         # jerk (change of command) weight
    P['v_tol'] = 0.5         # allowed overshoot above set speed in the constraint [m/s]
    P['a_comf'] = 1.5        # comfortable braking used in mode switching [m/s^2]
    P['d_margin'] = 10.0     # extra gap before spacing mode engages [m]
    P['d_hyst'] = 15.0       # hysteresis before returning to speed mode [m]
    P['e_cap'] = 8.0         # cap on positive spacing error seen by the MPC [m]
    P['hild_iter'] = 300
    P['hild_tol'] = 1e-9
    # PID baseline
    P['Kp_s'] = 0.20; P['Kd_s'] = 0.70; P['Ki_s'] = 0.01   # spacing loop
    P['Kp_v'] = 0.50; P['Ki_v'] = 0.05                     # speed loop
    return P

# ---------------------------------------------------------------- radar
def radar_frame(targets, P, rng):
    """targets: list of (range_m, radial_velocity_mps). Returns complex Ns x Nc frame."""
    n = np.arange(P['Ns']).reshape(-1, 1) / P['fs']
    m = np.arange(P['Nc']).reshape(1, -1)
    X = np.zeros((P['Ns'], P['Nc']), dtype=complex)
    for (R, vr) in targets:
        A = min(1.0, (P['R_ref'] / R) ** 2)
        for s in range(P['n_scat']):
            # a car is several reflectors (bumper, plate, wheels) whose echoes fluctuate
            amp = A * abs(rng.standard_normal() + 1j * rng.standard_normal()) / np.sqrt(2)
            Rs = R + P['scat_spacing'] * (s - 1)   # spread around the rear of the car
            vs = vr + P['scat_vel_std'] * rng.standard_normal()
            fb = 2.0 * P['S'] * Rs / P['c']
            fd = 2.0 * vs / P['lam']
            phi0 = 2 * np.pi * rng.random()
            X += amp * np.exp(1j * (2 * np.pi * (fb * n + fd * m * P['Tc']) + phi0))
    noise = P['noise_std'] * (rng.standard_normal(X.shape) + 1j * rng.standard_normal(X.shape))
    return X + noise

def hann_sym(N):
    k = np.arange(N)
    return 0.5 * (1 - np.cos(2 * np.pi * k / (N - 1)))

def range_doppler_map(X, P):
    w_r = hann_sym(P['Ns']).reshape(-1, 1)
    w_d = hann_sym(P['Nc']).reshape(1, -1)
    RD = np.fft.fft(X * w_r, axis=0)              # range FFT (fast time)
    RD = np.fft.fftshift(np.fft.fft(RD * w_d, axis=1), axes=1)  # Doppler FFT (slow time)
    return np.abs(RD) ** 2

def parabolic(pm, p0, pp):
    a = np.log(pm); b = np.log(p0); c = np.log(pp)
    den = a - 2 * b + c
    if den == 0:
        return 0.0
    return 0.5 * (a - c) / den

def radar_detect(Pw, P):
    """Nearest-target detection with sub-bin interpolation."""
    dR = P['c'] / (2 * P['B'])
    k_max = int(np.floor(P['R_det_max'] / dR))
    rp = Pw.max(axis=1)
    noise = np.median(Pw)
    thr = max(noise * P['cfar_factor'], rp[2:k_max + 1].max() * 10 ** (P['rel_thresh_db'] / 10))
    for k in range(2, k_max + 1):
        if rp[k] > thr and rp[k] >= rp[k - 1] and rp[k] >= rp[k + 1]:
            j = int(np.argmax(Pw[k, :]))
            dk = parabolic(rp[k - 1], rp[k], rp[k + 1])
            jm = (j - 1) % P['Nc']; jp = (j + 1) % P['Nc']
            dj = parabolic(Pw[k, jm], Pw[k, j], Pw[k, jp])
            R = (k + dk) * dR
            v_res = P['lam'] / (2 * P['Nc'] * P['Tc'])
            v = (j + dj - P['Nc'] / 2) * v_res
            return True, R, v
    return False, 0.0, 0.0

# ---------------------------------------------------------------- Kalman filter
def kalman_init(P):
    Ts = P['Ts']
    K = {}
    K['F'] = np.array([[1.0, Ts], [0.0, 1.0]])
    K['G'] = np.array([-0.5 * Ts ** 2, -Ts])          # input = ego acceleration
    q = P['sig_a'] ** 2
    K['Q'] = q * np.array([[Ts ** 4 / 4, Ts ** 3 / 2], [Ts ** 3 / 2, Ts ** 2]])
    K['R'] = np.diag([P['sig_R'] ** 2, P['sig_V'] ** 2])
    K['x'] = np.zeros(2)
    K['Pk'] = np.eye(2) * 10.0
    K['valid'] = False
    K['miss'] = 0
    return K

def kalman_step(K, det, zR, zV, a_ego, P):
    if K['valid']:
        # predict
        K['x'] = K['F'] @ K['x'] + K['G'] * a_ego
        K['Pk'] = K['F'] @ K['Pk'] @ K['F'].T + K['Q']
    if det:
        z = np.array([zR, zV])
        if (not K['valid']) or abs(zR - K['x'][0]) > P['gate']:
            # new track (first detection or target switch, e.g. cut-in)
            K['x'] = z.copy()
            K['Pk'] = K['R'].copy()
            K['valid'] = True
        else:
            S = K['Pk'] + K['R']               # H = I
            Kg = K['Pk'] @ np.linalg.inv(S)
            K['x'] = K['x'] + Kg @ (z - K['x'])
            K['Pk'] = (np.eye(2) - Kg) @ K['Pk']
        K['miss'] = 0
    elif K['valid']:
        K['miss'] += 1
        if K['miss'] > P['max_miss']:
            K['valid'] = False
    return K

# ---------------------------------------------------------------- MPC
def mpc_model_step(x, u, vL, P):
    Ts = P['Ts']; tau = P['tau']
    d, v, a = x
    return np.array([d + Ts * (vL - v) - 0.5 * Ts ** 2 * a,
                     v + Ts * a,
                     a + Ts / tau * (u - a)])

def mpc_init(P):
    Np, Nc = P['Np'], P['Ncu']
    # forced response: effect of each decision variable (input held after Nc)
    Gd = np.zeros((Np, Nc)); Gv = np.zeros((Np, Nc))
    for j in range(Nc):
        x = np.zeros(3)
        for k in range(Np):
            u = 1.0 if (k == j or (j == Nc - 1 and k >= Nc - 1)) else 0.0
            x = mpc_model_step(x, u, 0.0, P)
            Gd[k, j] = x[0]; Gv[k, j] = x[1]
    D = np.eye(Nc) - np.eye(Nc, k=-1)                   # U(j) - U(j-1)
    Ge = Gd
    I = np.eye(Nc)
    H_sp = 2 * (P['w_e'] * Ge.T @ Ge + P['w_v'] * Gv.T @ Gv + P['w_u'] * I + P['w_du'] * D.T @ D)
    H_spd = 2 * (P['w_s'] * Gv.T @ Gv + P['w_u'] * I + P['w_du'] * D.T @ D)
    ci = np.arange(P['con_step'] - 1, Np, P['con_step'])  # constrained prediction steps
    M = np.vstack([I, -I, D, -D, Gv[ci, :], -Gd[ci, :]])
    M_ = {'Gd': Gd, 'Gv': Gv, 'Ge': Ge, 'D': D, 'ci': ci, 'M': M}
    for name, H in (('sp', H_sp), ('spd', H_spd)):
        Hinv = np.linalg.inv(H)
        M_['Hinv_' + name] = Hinv
        M_['Kd_' + name] = M @ Hinv @ M.T
    M_['u_prev'] = 0.0
    M_['a_hat'] = 0.0
    return M_

def hildreth(Kd, dvec, P):
    n = len(dvec)
    lam = np.zeros(n)
    for it in range(P['hild_iter']):
        lam_old = lam.copy()
        for i in range(n):
            w = -(dvec[i] + Kd[i, :] @ lam - Kd[i, i] * lam[i]) / Kd[i, i]
            lam[i] = max(0.0, w)
        if np.sum((lam - lam_old) ** 2) < P['hild_tol']:
            break
    return lam, it + 1

def mpc_step(Mc, spacing_mode, d, v, vL, P):
    Np, Nc = P['Np'], P['Ncu']
    a = Mc['a_hat']               # actuator state from the internal first-order model
    # free response (no future input)
    dfree = np.zeros(Np); vfree = np.zeros(Np)
    x = np.array([d, v, a])
    for k in range(Np):
        x = mpc_model_step(x, 0.0, vL, P)
        dfree[k] = x[0]; vfree[k] = x[1]
    up = Mc['u_prev']
    e1 = np.zeros(Nc); e1[0] = 1.0
    D, Gv, Ge = Mc['D'], Mc['Gv'], Mc['Ge']
    if spacing_mode:
        d_des = P['d0'] + P['T_h'] * min(max(vL, 0.0), P['v_set'])   # desired gap at the lead's speed
        efree = np.minimum(dfree - d_des, P['e_cap'])
        f = 2 * (P['w_e'] * Ge.T @ efree + P['w_v'] * Gv.T @ (vfree - vL) - P['w_du'] * D.T @ (up * e1))
        Hinv, Kd = Mc['Hinv_sp'], Mc['Kd_sp']
        dmin_rhs = dfree[Mc['ci']] - P['d_min']
    else:
        f = 2 * (P['w_s'] * Gv.T @ (vfree - P['v_set']) - P['w_du'] * D.T @ (up * e1))
        Hinv, Kd = Mc['Hinv_spd'], Mc['Kd_spd']
        dmin_rhs = np.full(len(Mc['ci']), 1e6)       # gap constraint inactive
    gam = np.concatenate([np.full(Nc, P['a_max']), np.full(Nc, -P['a_min']),
                          P['du_max'] + up * e1, P['du_max'] - up * e1,
                          P['v_set'] + P['v_tol'] - vfree[Mc['ci']], dmin_rhs])
    U0 = -Hinv @ f
    viol = Mc['M'] @ U0 - gam
    iters = 0
    if np.any(viol > 0):
        lam, iters = hildreth(Kd, -viol, P)          # dvec = gam - M U0 = -viol
        U = U0 - Hinv @ (Mc['M'].T @ lam)
    else:
        U = U0
    u = min(P['a_max'], max(P['a_min'], U[0]))
    Mc['u_prev'] = u
    Mc['a_hat'] += P['Ts'] / P['tau'] * (u - Mc['a_hat'])
    return u, iters

def mode_logic(valid, d, vr, v, spacing_prev, P):
    """Spacing mode when a target is close enough that we must start reacting to it."""
    if not valid:
        return False
    d_des = P['d0'] + P['T_h'] * v
    if v + vr > P['v_set'] + P['v_tol'] and d > d_des:
        return False          # target faster than set speed and not too close: just cruise
    closing = max(0.0, -vr)
    d_on = d_des + closing ** 2 / (2 * P['a_comf']) + P['d_margin']
    if spacing_prev:
        return d < d_on + P['d_hyst']
    return d < d_on

# ---------------------------------------------------------------- PID baseline
def pid_init():
    return {'Ie': 0.0, 'Iv': 0.0, 'u_prev': 0.0}

def pid_step(C, valid, d, vr, v, P):
    Ts = P['Ts']
    u_speed = P['Kp_v'] * (P['v_set'] - v) + P['Ki_v'] * C['Iv']
    if valid:
        e = d - (P['d0'] + P['T_h'] * v)
        u_space = P['Kp_s'] * e + P['Kd_s'] * vr + P['Ki_s'] * C['Ie']
        u_raw = min(u_speed, u_space)
        spacing_active = u_space < u_speed
    else:
        e = 0.0
        u_raw = u_speed
        spacing_active = False
    u = min(P['a_max'], max(P['a_min'], u_raw))
    u = min(C['u_prev'] + P['du_max'], max(C['u_prev'] - P['du_max'], u))   # jerk limit
    saturated = (u != u_raw)
    # conditional integration (anti-windup)
    if not saturated:
        if spacing_active:
            C['Ie'] += e * Ts
        else:
            C['Iv'] += (P['v_set'] - v) * Ts
    C['u_prev'] = u
    return u

# ---------------------------------------------------------------- scenario
def scenario_step(S, t, dt):
    """Advance the lead and cut-in vehicles. S holds their positions and speeds."""
    v_tgt = 15.0 if t < 40 else (5.0 if t < 55 else 25.0)
    if S['vL'] > v_tgt + 1e-9:
        aL = -3.0
    elif S['vL'] < v_tgt - 1e-9:
        aL = 1.5
    else:
        aL = 0.0
    vnew = S['vL'] + aL * dt
    if (aL < 0 and vnew < v_tgt) or (aL > 0 and vnew > v_tgt):
        vnew = v_tgt
    S['xL'] += 0.5 * (S['vL'] + vnew) * dt
    S['vL'] = vnew
    if S['cut_active']:
        S['xC'] += S['vC'] * dt
    return S

def road_grade_accel(t):
    return -9.81 * 0.05 if 30.0 <= t < 38.0 else 0.0   # 5 % uphill

def run_sim(controller, P, seed=1, T_end=85.0, log_radar_at=None):
    rng = np.random.default_rng(seed)
    Ts = P['Ts']; nsub = 10; dt = Ts / nsub
    N = int(round(T_end / Ts))
    ego = {'x': 0.0, 'v': 20.0, 'a': 0.0}
    S = {'xL': 180.0, 'vL': 15.0, 'cut_active': False, 'xC': 0.0, 'vC': 16.0}
    K = kalman_init(P)
    Mc = mpc_init(P) if controller == 'MPC' else None
    C = pid_init() if controller == 'PID' else None
    u = 0.0
    spacing = False
    log = {k: np.zeros(N) for k in ['t', 'v', 'a', 'u', 'gap_true', 'vrel_true', 'det', 'zR', 'zV',
                                     'dhat', 'vrhat', 'valid', 'vL_true', 'mode', 'iters', 'a_meas', 'v_meas']}
    rd_snapshot = None
    a_meas = 0.0
    for k in range(N):
        t = k * Ts
        if (not S['cut_active']) and t >= 70.0:
            S['cut_active'] = True
            S['xC'] = ego['x'] + 20.0
        # --- truth: nearest in-lane target
        targets = []
        gapL = S['xL'] - ego['x']
        targets.append((gapL, S['vL'] - ego['v']))
        if S['cut_active']:
            targets.append((S['xC'] - ego['x'], S['vC'] - ego['v']))
        gap_true, vrel_true = min(targets, key=lambda z: z[0])
        vis = [tg for tg in targets if tg[0] <= 200.0]
        # --- radar frame + processing
        X = radar_frame(vis, P, rng)
        Pw = range_doppler_map(X, P)
        if log_radar_at is not None and abs(t - log_radar_at) < 1e-6:
            rd_snapshot = Pw.copy()
        det, zR, zV = radar_detect(Pw, P)
        # --- ego sensors
        v_meas = ego['v'] + 0.05 * rng.standard_normal()
        # --- estimation
        K = kalman_step(K, det, zR, zV, a_meas, P)
        dhat, vrhat = K['x']
        # --- control
        iters = 0
        if controller == 'MPC':
            spacing = mode_logic(K['valid'], dhat, vrhat, v_meas, spacing, P)
            u, iters = mpc_step(Mc, spacing, dhat, v_meas, v_meas + vrhat, P)
        else:
            u = pid_step(C, K['valid'], dhat, vrhat, v_meas, P)
        # --- log
        for name, val in (('t', t), ('v', ego['v']), ('a', ego['a']), ('u', u), ('gap_true', gap_true),
                          ('vrel_true', vrel_true), ('det', det), ('zR', zR), ('zV', zV), ('dhat', dhat),
                          ('vrhat', vrhat), ('valid', K['valid']), ('vL_true', vrel_true + ego['v']),
                          ('mode', (1 if spacing else 0) if controller == 'MPC' else (1 if K['valid'] else 0)), ('iters', iters), ('a_meas', a_meas),
                          ('v_meas', v_meas)):
            log[name][k] = val
        # --- plant: continuous dynamics integrated with 10 sub-steps (u held, ZOH)
        v_start = ego['v']
        for _ in range(nsub):
            tt = t + _ * dt
            ego['a'] += dt / P['tau'] * (u - ego['a'])
            acc_total = ego['a'] + road_grade_accel(tt)
            vnew = max(0.0, ego['v'] + acc_total * dt)
            ego['x'] += 0.5 * (ego['v'] + vnew) * dt
            ego['v'] = vnew
            S = scenario_step(S, tt, dt)
        a_meas = (ego['v'] - v_start) / Ts + 0.05 * rng.standard_normal()   # IMU-like measured accel
    return log, rd_snapshot

def metrics(log, P):
    t = log['t']; gap = log['gap_true']; v = log['v']; a = log['a']
    jerk = np.diff(a) / P['Ts']
    follow = (t >= 47) & (t < 55)
    grade = (t >= 30) & (t < 38)
    ss_err = gap[follow] - (P['d0'] + P['T_h'] * v[follow])
    with np.errstate(divide='ignore', invalid='ignore'):
        ttc = np.where(log['vrel_true'] < -0.1, gap / -log['vrel_true'], np.inf)
    thw = gap / np.maximum(v, 0.1)
    return {
        'min_gap_m': gap.min(),
        'min_time_gap_s': thw[t > 10].min(),
        'min_TTC_s': ttc.min(),
        'max_decel_mps2': a.min(),
        'max_accel_mps2': a.max(),
        'max_speed_mps': v.max(),
        'rms_jerk_mps3': np.sqrt(np.mean(jerk ** 2)),
        'spacing_err_rms_47_55s_m': np.sqrt(np.mean(ss_err ** 2)),
        'max_spacing_err_on_grade_m': np.abs(gap[grade] - (P['d0'] + P['T_h'] * v[grade])).max(),
    }

if __name__ == '__main__':
    import time
    P = acc_params()
    for c in ('MPC', 'PID'):
        t0 = time.time()
        log, _ = run_sim(c, P)
        print(c, f'{time.time()-t0:.1f}s')
        for kk, vv in metrics(log, P).items():
            print(f'  {kk:28s} {vv:8.3f}')
