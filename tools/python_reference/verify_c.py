import os, numpy as np
R = os.path.join(os.path.dirname(__file__), '..', '..', 'results')
ok = True
for c in ('mpc', 'pid'):
    ref = np.genfromtxt(os.path.join(R, f'test_vectors_{c}.csv'), delimiter=',', skip_header=1)
    out = np.genfromtxt(os.path.join(R, f'c_output_{c}.csv'), delimiter=',', skip_header=1)
    eu = np.abs(ref[:, 6] - out[:, 1]).max(); ed = np.abs(ref[:, 7] - out[:, 2]).max()
    ev = np.abs(ref[:, 8] - out[:, 3]).max(); mm = int((ref[:, 9] != out[:, 4]).sum())
    p = eu < 1e-9 and ed < 1e-9 and ev < 1e-9 and mm == 0
    ok &= p
    print(f"{c.upper()}: max|du| = {eu:.2e}  max|dd| = {ed:.2e}  max|dvr| = {ev:.2e}  mode mismatches = {mm}  -> {'PASS' if p else 'FAIL'}")
print('ALL PASS' if ok else 'FAILED')
