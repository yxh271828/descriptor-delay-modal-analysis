"""Check the saved MATLAB case results without rerunning simulations."""
from pathlib import Path
import json
import numpy as np
from scipy.io import loadmat

root = Path(__file__).resolve().parent / 'case_results'
d = loadmat(root / 'results.mat', squeeze_me=True)
m = json.loads((root / 'metrics.json').read_text())
t = d['t']
assert t[0] == 0 and t[-1] == 10
assert np.allclose(np.diff(t), 0.01)
assert np.linalg.matrix_rank(d['T']) == 3
assert all(n == len(m['roots']) for n in m['rootCounts'])
lam = complex(*m['lambda'])
Delta = lam*d['T']-d['J0']-d['J1']*np.exp(-lam*float(d['tau']))
assert np.linalg.norm(Delta@d['v']) < 1e-10
assert np.linalg.norm(d['w'].conj()@Delta) < 1e-10
normal = d['w'].conj()@(d['T']+float(d['tau'])*d['J1']*np.exp(-lam*float(d['tau'])))@d['v']
assert abs(normal-1) < 1e-10
err = np.linalg.norm(d['z']-d['zRef'])/np.linalg.norm(d['zRef'])
assert np.isclose(err,m['modalError'],rtol=1e-8)
assert err < 1e-6
assert m['quadratureChange'] < 1e-6
assert m['pairingError'] < 1e-6
assert m['pureModeOutputError'] < 1e-6
integrate = getattr(np,'trapezoid',None)
if integrate is None: integrate = np.trapz
errors = np.sqrt(integrate((d['Y']-d['Yhat'])**2,t,axis=1)/integrate(d['Y']**2,t,axis=1))
assert np.allclose(errors,m['outputRelativeErrors'],rtol=1e-10)
assert np.isclose(m['inputPeak'][0]/m['inputPeak'][1],m['controllability'][0]/m['controllability'][1],rtol=1e-5)
assert np.isclose(m['fittedSpeedRatio'],m['speedAmplitudeRatio'],rtol=1e-6)
assert m['algebraicError'] < 1e-12
print('All saved-result checks passed (0-10 s).')
print(f'Projection error: {100*err:.9g}%')
print(f'Tie-line reconstruction error: {100*errors[2]:.9g}%')
