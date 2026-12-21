"""Construct R=3 from reference modal data; standard library only."""
import csv, json, math
from pathlib import Path
root=Path(__file__).resolve().parents[1]
b=json.loads((root/'reference/python-baseline.json').read_text())
w=[x*x for x in b['expected']['beta'][:2]]
alpha=.9
def ec(t): return (1+t*t)**(-(alpha+1)/2)
def es(t): return t*ec(t)
rows=list(csv.DictReader((root/'reference/python-curves.csv').open()))
a=[]
for i in [1,2]:
    row=next(r for r in rows if int(r['mode'])==i and int(r['index'])==1)
    a.append(w[i-1]**2*.71*es(.5)/(float(row['omega'])-.05)/float(row['a0']))
# At R=3 the equality of a0 reduces to es(t2)/es(t1)=C.
c=3*a[1]*w[0]**2/(a[0]*w[1]**2)
t1=1.
lo,hi=0.,min(t1,1/math.sqrt(alpha))
for _ in range(100):
    mid=(lo+hi)/2
    if es(mid)<c*es(t1): lo=mid
    else: hi=mid
t2=(lo+hi)/2
mu=(9*w[0]**2-w[1]**2)/(9*w[0]**2*ec(t1)-w[1]**2*ec(t2))
shift1=w[0]*math.sqrt(1-mu*ec(t1))
p=2*shift1/(t1-t2)
points=[]
for i,t in enumerate([t1,t2]):
    shift=w[i]*math.sqrt(1-mu*ec(t))
    points.append(dict(sigma=p*t,omega=p*t+shift,shift=shift,a0=w[i]**2*mu*es(t)/shift/a[i]))
print(json.dumps(dict(aii=a,mu=mu,p=p,alpha=alpha,points=points,ratio=points[1]['shift']/points[0]['shift']),indent=2))
