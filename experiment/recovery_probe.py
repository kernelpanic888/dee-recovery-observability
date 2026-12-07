import importlib.util, json, hashlib
from pathlib import Path
import numpy as np

root=Path(__file__).parent
src=root/'reproduce/evolve_dee_reduced.py'
spec=importlib.util.spec_from_file_location('dee',src)
m=importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
baseline=[m.run(n)[3] for n in (201,401,801,1601)]

def probe(n,amp=.02,velocity=False,T=40):
    r=np.linspace(m.RMIN,m.RMAX,n); h=r[1]-r[0]
    steps=int(np.ceil(T/(m.CFL*h))); dt=T/steps
    g=np.exp(-((r-m.CENTER)/m.WIDTH)**2)
    u=np.full(n,m.RHO)+(0 if velocity else amp*g)
    mass=np.sqrt(2*m.LAM*m.RHO2)
    p=amp*mass*g if velocity else np.zeros(n)
    def metrics():
        z=u-m.RHO
        rms=lambda x: float(np.sqrt(np.trapezoid(r*x*x,r)/np.trapezoid(r,r)))
        energy=float(np.trapezoid(r*(.5*p*p+.5*np.gradient(u,h)**2+.25*m.LAM*(u*u-m.RHO2)**2),r))
        return rms(z),float(np.hypot(rms(z),rms(p)/mass)),energy
    initial=metrics(); rows=[]; amin=float(u.min())
    for k in range(steps+1):
        if k%max(1,steps//2000)==0 or k==steps:
            a,b,e=metrics(); rows.append([k*dt,a,b,e])
        if k==steps: break
        p+=.5*dt*m.rhs(r,u); u+=dt*p; p+=.5*dt*m.rhs(r,u)
        amin=min(amin,float(u.min()))
    arr=np.array(rows); norm=initial[1]
    after=arr[:,0]>=1
    return {'n':n,'amplitude':amp,'velocity_only':velocity,'T':T,'initial_field_rms':initial[0],
            'initial_state_distance':norm,'min_rho_over_time':amin,
            'minimum_field_distance_ratio_after_t1':float(arr[after,1].min()/norm),
            'minimum_full_state_distance_ratio_after_t1':float(arr[after,2].min()/norm),
            'final_full_state_distance_ratio':float(arr[-1,2]/norm),
            'energy_relative_drift_max_sampled':float(np.max(np.abs(arr[:,3]/initial[2]-1))),
            'trace':rows}

out={'source_sha256':hashlib.sha256(src.read_bytes()).hexdigest(),
     'scope':'Independent rerun of reduced fixed-background radial model; no metric evolution. Diagnostic thresholds exploratory, not preregistered.',
     'baseline':baseline,'probes':[probe(n,velocity=v) for n in (401,801) for v in (False,True)]}
(root/'recovery_probe.json').write_text(json.dumps(out,indent=2))
print(json.dumps({**out,'probes':[{k:v for k,v in x.items() if k!='trace'} for x in out['probes']]},indent=2))
