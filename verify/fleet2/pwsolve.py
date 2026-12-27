"""Solver experiments for one piecewise box (cached sectors). Not a result file; the chosen settings go into certify_pw.py."""
import sys, time, pickle, os, json
net, dd, dv = sys.argv[1], float(sys.argv[2]), float(sys.argv[3])
sys.argv = ['x', net, '0.5', '3', '15']
exec(open('certify_pw.py').read().split('if __name__')[0])
import numpy as np, warnings, cvxpy as cp; warnings.filterwarnings('ignore')
opts = np.array([4, 0, 0, 0, 0, 0.5]); Z, Vth = S['Z'], S['Vth']; x, r = fs.equilibrium(1.0, Z, Vth, opts)
fn = f'pwsec_{net}_{dd}_{dv}.pkl'
if os.path.exists(fn): ms = pickle.load(open(fn, 'rb'))
else:
    ms = [mode_sectors(x[i], x[8 + i], x[12 + i], dd, dv) for i in range(4)]; pickle.dump(ms, open(fn, 'wb'))
As, B, Cm, kk, boxes, info = build_pw(H, D, Z, ms, dd, dv)
print('nA', len(As), [round(lf.vertex_test(A, B, Cm, kk, samples=300), 3) for A in As], flush=True)
k = 16; m = B.shape[1]
for tsc in (10.0, 100.0, 1000.0):
    for beta in (0.05, 0.01):
        for obj in ('trace', 'margin'):
            t0 = time.time()
            sv = lf.scaling(4, boxes[0][1], boxes[-1][1]); Sm = np.diag(sv); Si = np.diag(1 / sv)
            Bs_, Cs_ = Sm @ B / tsc, Cm @ Si
            P = cp.Variable((k, k), symmetric=True); lam = cp.Variable(m); tt = cp.Variable()
            X = P @ Bs_ + Cs_.T @ cp.diag(cp.multiply(kk, lam))
            cons = [lam >= 1e-9]
            for A in As:
                Asc = Sm @ A @ Si / tsc
                L = cp.bmat([[Asc.T @ P + P @ Asc + (beta / tsc) * P, X], [X.T, -2 * cp.diag(lam)]])
                cons.append(0.5 * (L + L.T) << (-tt if obj == 'margin' else -1e-6) * np.eye(k + m))
            for (cv, mm) in boxes:
                c_ = (Si @ cv).reshape(-1, 1)
                cons.append(cp.bmat([[np.array([[mm ** 2 * (1 - 1e-4)]]), c_.T], [c_, P]]) >> 0)
            if obj == 'margin': cons += [tt <= 1, cp.trace(P) <= 1e3]
            prob = cp.Problem(cp.Maximize(tt) if obj == 'margin' else cp.Minimize(cp.trace(P)), cons)
            try:
                prob.solve(solver='CLARABEL', max_iter=500); st = prob.status
            except Exception as e:
                st = 'error'
            ok = None
            if P.value is not None and st in ('optimal', 'optimal_inaccurate'):
                Po = Sm @ (0.5 * (P.value + P.value.T)) @ Sm; Po = 0.5 * (Po + Po.T)
                lamo = np.maximum(np.asarray(lam.value).reshape(-1), 1e-12) * tsc
                Pinv = np.linalg.inv(Po); wst = max(float(cv @ Pinv @ cv) / mm ** 2 for (cv, mm) in boxes)
                if wst > 1 - 1e-4: Po *= wst / (1 - 1e-4); lamo *= wst / (1 - 1e-4)
                ok = all(lf.verify(A, B, Cm, kk, boxes, Po, lamo, beta=beta)['ok'] for A in As)
            print(json.dumps(dict(tsc=tsc, beta=beta, obj=obj, status=st, margin=None if tt.value is None else float(tt.value), interval_ok=ok, s=round(time.time() - t0, 1))), flush=True)
