"""Development-only oracle: execute the original Python main without GUI or file writes.
Run from the repository root with numpy scipy sympy matplotlib installed.
"""
import csv
import runpy
import sys
import warnings
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
plt.show = lambda: None
plt.savefig = lambda *a, **k: None
lower = '--lower' in sys.argv
points = [0] + [.05*(j/1024)**3 for j in [64,128,256,512,768]] + [.05]
sys.argv = ['programmOneDisk-2.py', '.05', '.3', '.25', '1', '.5', '.71', '.1', '.1', '.9', '.05', '.1']
with warnings.catch_warnings(record=True) as caught:
    if lower:
        source = Path('src/programmOneDisk-2.py').read_text().replace(
            '        for sigma in sigma_list:',
            f'        sigma_list = {points!r}\n        for sigma in sigma_list:', 1)
        data = {'__name__': '__main__'}
        exec(compile(source, 'programmOneDisk-2.py', 'exec'), data)
    else:
        data = runpy.run_path('src/programmOneDisk-2.py', run_name='__main__')
if len(data.get('a0', [[]])[0]) != (len(points) if lower else 1001):
    raise RuntimeError(f'Original main failed: {[str(w.message) for w in caught]}')
with Path('reference/python-modes.csv').open('w') as f:
    writer = csv.writer(f)
    writer.writerow(['mode','x','value'])
    for i in range(5):
        v = data['calculateV'](data['beta'][i], data['coef'][i])
        for x in [0,.1,.2,.25,.3,.4,.5,.6,.7,.8,.9,1]:
            writer.writerow([i+1,x,float(v(x))])
with Path('reference/python-lower-curves.csv' if lower else 'reference/python-curves.csv').open('w') as f:
    writer = csv.writer(f)
    writer.writerow(['mode','index','sigma','a0','omega'])
    for i in range(5):
        for j in (range(len(points)) if lower else [0,1,20,100,500,1000]):
            writer.writerow([i+1,j,data['sigma_massiv'][j],float(data['a0'][i][j]),float(data['bigOmega'][i][j])])
print('Exported numerical Python fixtures.')
