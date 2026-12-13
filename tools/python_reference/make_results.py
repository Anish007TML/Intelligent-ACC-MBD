import os, sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(__file__))
from acc_reference import acc_params, run_sim, metrics

OUT = os.path.join(os.path.dirname(__file__), '..', '..', 'results')
os.makedirs(OUT, exist_ok=True)
P = acc_params()
LM, rd = run_sim('MPC', P, seed=1, log_radar_at=71.0)
LP, _ = run_sim('PID', P, seed=1)
mM, mP = metrics(LM, P), metrics(LP, P)
lines = [f"{'Metric':30s} {'MPC':>10s} {'PID':>10s}"]
for k in mM:
    lines.append(f"{k:30s} {mM[k]:10.3f} {mP[k]:10.3f}")
ok = (LM['det'] == 1) & (LM['t'] > 10)
lines.append(f"\nRadar range error RMS  : {np.sqrt(np.mean((LM['zR'][ok]-LM['gap_true'][ok])**2)):.3f} m")
lines.append(f"Kalman range error RMS : {np.sqrt(np.mean((LM['dhat'][ok]-LM['gap_true'][ok])**2)):.3f} m")
lines.append(f"Radar velocity error RMS : {np.sqrt(np.mean((LM['zV'][ok]-LM['vrel_true'][ok])**2)):.3f} m/s")
lines.append(f"Kalman velocity error RMS: {np.sqrt(np.mean((LM['vrhat'][ok]-LM['vrel_true'][ok])**2)):.3f} m/s")
lines.append(f"Max QP iterations      : {int(LM['iters'].max())}")
lines.append(f"Steps needing the QP solver: {int((LM['iters']>0).sum())} of {len(LM['t'])}")
txt = "\n".join(lines); print(txt)
open(os.path.join(OUT, 'metrics_reference_run.txt'), 'w').write(txt + "\n")

def export(L, fn):
    with open(fn, 'w') as f:
        f.write('t,det,zR,zV,v_meas,a_meas,u,dhat,vrhat,mode\n')
        for k in range(len(L['t'])):
            f.write('%.17g,%d,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%d\n' % (
                L['t'][k], int(L['det'][k]), L['zR'][k], L['zV'][k], L['v_meas'][k], L['a_meas'][k],
                L['u'][k], L['dhat'][k], L['vrhat'][k], int(L['mode'][k])))
export(LM, os.path.join(OUT, 'test_vectors_mpc.csv'))
export(LP, os.path.join(OUT, 'test_vectors_pid.csv'))

plt.rcParams.update({'font.size': 10})
# fig 1 range-doppler
dR = P['c']/(2*P['B']); v_res = P['lam']/(2*P['Nc']*P['Tc'])
fig, ax = plt.subplots(figsize=(8, 5))
img = 10*np.log10(rd/rd.max())
ext = [(-P['Nc']/2-0.5)*v_res, (P['Nc']/2-0.5)*v_res, -0.5*dR, (P['Ns']-0.5)*dR]
im = ax.imshow(img, origin='lower', aspect='auto', extent=ext, vmin=-60, vmax=0, cmap='viridis')
ax.set_ylim(0, 100); ax.set_xlim(-20, 20)
ax.set_xlabel('Relative velocity [m/s]'); ax.set_ylabel('Range [m]')
ax.set_title('Range-Doppler map at t = 71 s: cut-in car (near) and lead car (far)')
fig.colorbar(im, label='Power [dB]'); fig.tight_layout(); fig.savefig(os.path.join(OUT, 'fig1_range_doppler.png'), dpi=110)
# fig 2 closed loop
t = LM['t']
fig, ax = plt.subplots(4, 1, figsize=(10, 10), sharex=True)
ax[0].plot(t, LM['vL_true'], 'k', lw=1, label='Vehicle ahead')
ax[0].plot(t, LM['v'], 'b', label='Ego (MPC)'); ax[0].plot(t, LP['v'], 'r', label='Ego (PID)')
ax[0].set_ylabel('Speed [m/s]'); ax[0].legend(loc='lower left', fontsize=8)
ax[0].set_title('Approach, follow, 5 % hill (30-38 s), hard braking (40 s), lead speeds off (55 s), cut-in (70 s)', fontsize=10)
ax[1].plot(t, LM['gap_true'], 'b', label='MPC'); ax[1].plot(t, LP['gap_true'], 'r', label='PID')
ax[1].plot(t, P['d0']+P['T_h']*LM['v'], 'b--', lw=0.8, label='Desired (MPC)')
ax[1].set_ylim(0, 160); ax[1].set_ylabel('Gap [m]'); ax[1].legend(fontsize=8)
ax[2].plot(t, LM['a'], 'b', label='MPC'); ax[2].plot(t, LP['a'], 'r', label='PID')
ax[2].axhline(P['a_min'], color='k', ls=':'); ax[2].axhline(P['a_max'], color='k', ls=':')
ax[2].set_ylabel('Accel [m/s$^2$]'); ax[2].legend(fontsize=8)
ax[3].step(t, LM['mode'], 'b', where='post'); ax[3].set_yticks([0, 1]); ax[3].set_yticklabels(['Speed', 'Spacing'])
ax[3].set_ylim(-0.2, 1.2); ax[3].set_ylabel('MPC mode'); ax[3].set_xlabel('Time [s]')
for a in ax: a.grid(alpha=0.3)
fig.tight_layout(); fig.savefig(os.path.join(OUT, 'fig2_mpc_vs_pid.png'), dpi=110)
# fig 3 kalman
w = (t >= 44) & (t < 54); dz = LM['det'] == 1
fig, ax = plt.subplots(figsize=(9, 4))
ax.plot(t[w & dz], LM['zR'][w & dz]-LM['gap_true'][w & dz], '.', color='0.6', label='Raw radar')
ax.plot(t[w], LM['dhat'][w]-LM['gap_true'][w], 'b', lw=1.5, label='Kalman estimate')
ax.set_ylabel('Range error [m]'); ax.set_xlabel('Time [s]'); ax.grid(alpha=0.3); ax.legend()
ax.set_title('Range error: raw radar vs Kalman filter')
fig.tight_layout(); fig.savefig(os.path.join(OUT, 'fig3_kalman.png'), dpi=110)
print('saved to', os.path.abspath(OUT))
