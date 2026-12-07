"""Frozen-protocol DEE radial recovery/observability experiment. No external writes."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
os.environ['OMP_NUM_THREADS']='1'
import json, hashlib, time
from pathlib import Path
import numpy as np

ROOT=Path(__file__).parent
PROTOCOL=json.loads((ROOT/'heldout_protocol.json').read_text())
M2=7.56; MASS=np.sqrt(M2); EQ=np.sqrt(.945)
T=40.; TS=np.linspace(0,T,801)

def shape(r,name):
    gauss=lambda c,w: np.exp(-((r-c)/w)**2)
    f={'g55':lambda:gauss(3,.55),'g80':lambda:gauss(3,.8),
       'shift':lambda:gauss(5,.55),'double':lambda:gauss(2.5,.55)+gauss(5,.55),
       'dipole':lambda:gauss(2.5,.55)-gauss(3.5,.55),
       'ripple':lambda:gauss(3,.8)*np.cos(8*(r-3))}[name]()
    return f/np.max(np.abs(f))

CASES=[]
for split,amps,profiles in [('calibration',[-.02,-.01,.01,.02],['g55']),
                           ('heldout',[-.1,-.05,.05,.1],['g55','g80','shift','double','dipole','ripple']),
                           ('damped_control',[-.05,.05],['g55','g80'])]:
    for profile in profiles:
        for amp in amps:
            for channel in ['displacement','velocity']:
                CASES.append(dict(id=f'{split}_{profile}_{amp}_{channel}',split=split,profile=profile,amp=amp,channel=channel,gamma=1. if split=='damped_control' else 0.))

def events(values):
    # values: sample,case; actual samples spaced 0.05, criterion at t>=1
    hold=int(np.ceil((5/MASS)/.05))+1
    out=[]
    for v in values.T:
        run=0; found=None
        for j,x in enumerate(v):
            run=run+1 if TS[j]>=1 and x<=.1 else 0
            if run>=hold:
                found=float(TS[j-hold+1]); break
        out.append(found)
    return out

def run(n):
    clock=time.monotonic(); r=np.linspace(.5,8,n); h=r[1]-r[0]
    weights=r.copy(); weights[[0,-1]]*=.5; weights/=weights.sum(); sw=np.sqrt(weights)
    N=len(CASES); U=56; K=16; NB=32
    steps=int(np.ceil(T/(.2*h))); dt=T/steps
    ix=np.rint(TS/dt).astype(int)
    # Never use sensor observations beyond the frozen t<=1 cutoff.
    ix[TS<=1]=np.floor(TS[TS<=1]/dt).astype(int)
    sample_for={int(k):j for j,k in enumerate(ix)}
    initial=np.stack([c['amp']*shape(r,c['profile']) for c in CASES])
    z=np.zeros((N+U+NB,n)); p=np.zeros_like(z)
    for i,c in enumerate(CASES):
        if c['channel']=='displacement': z[i]=initial[i]
        else: p[i]=MASS*initial[i]
    z[N:N+U]=z[:U]; p[N:N+U]=p[:U]
    basis=np.cos(np.arange(K)[:,None]*np.pi*(r-.5)/7.5)
    z[N+U:N+U+K]=basis; p[N+U+K:]=MASS*basis
    gamma=np.zeros(len(z)); gamma[:N]=[c['gamma'] for c in CASES]
    def accel(u):
        a=np.empty_like(u)
        a[:,1:-1]=(u[:,2:]-2*u[:,1:-1]+u[:,:-2])/h**2+(u[:,2:]-u[:,:-2])/(2*h*r[1:-1])
        a[:,0]=2*(u[:,1]-u[:,0])/h**2; a[:,-1]=2*(u[:,-2]-u[:,-1])/h**2
        a-=M2*u
        a[:N]-=12*EQ*u[:N]**2+4*u[:N]**3
        return a
    def features(u,v):
        return np.concatenate([u*sw,v*sw/MASS,np.gradient(u,h,axis=1)*sw/MASS],axis=1)
    f0=features(z[:N],p[:N]); norm0=np.sqrt(np.sum(f0*f0,axis=1))
    energy0=np.sum(weights*(.5*p[:N]**2+.5*np.gradient(z[:N],h,axis=1)**2+((EQ+z[:N])**2-EQ**2)**2),axis=1)
    gram=(basis*weights)@basis.T
    coeff0=np.concatenate([np.linalg.solve(gram,(basis*weights)@z[:U].T).T,np.linalg.solve(gram,(basis*weights)@(p[:U]/MASS).T).T],axis=1)
    counts=[3,7]; sensors={}; earlyH={q:[] for q in counts}; earlyY={q:[] for q in counts}
    for q in counts:
        positions=.5+7.5*np.arange(1,q+1)/(q+1)
        lo=np.searchsorted(r,positions)-1; alpha=(positions-r[lo])/h
        sensors[q]=(lo,alpha)
    def observe(u,q):
        lo,a=sensors[q]; return u[:,lo]*(1-a)+u[:,lo+1]*a
    ridge=PROTOCOL['ridge_candidates']; coeffs=None
    norms=[]; energies=[]; sensorvals={q:[] for q in counts}; prednorm=[]
    errors=None; err_full=0.; error_samples=0
    mineq=np.full(N,np.inf); maxdrift=np.zeros(N)
    for k in range(steps+1):
        mineq=np.minimum(mineq,np.min(EQ+z[:N],axis=1))
        if k in sample_for:
            j=sample_for[k]; actual_t=k*dt
            fn=features(z[:N],p[:N]); bfeatures=features(z[N+U:],p[N+U:]); G=bfeatures@bfeatures.T
            norms.append(np.sqrt(np.sum(fn*fn,axis=1))/norm0)
            e=np.sum(weights*(.5*p[:N]**2+.5*np.gradient(z[:N],h,axis=1)**2+((EQ+z[:N])**2-EQ**2)**2),axis=1)
            energies.append(e/energy0); maxdrift=np.maximum(maxdrift,np.abs(e/energy0-1))
            for q in counts:
                obs=observe(z[:N],q); sensorvals[q].append(np.sqrt(np.mean(obs**2,axis=1))/norm0)
                if TS[j]<=1:
                    earlyH[q].append(observe(z[N+U:],q).T)
                    earlyY[q].append(obs[:U].T)
            if j==20:
                coeffs=[coeff0]; labels=['full_basis']
                for q in counts:
                    H=np.concatenate(earlyH[q],axis=0); Y=np.concatenate(earlyY[q],axis=0)
                    u,s,vt=np.linalg.svd(H,full_matrices=False)
                    for l in ridge:
                        inv=np.where(s>s[0]*1e-12,1/s,0) if l==0 else s/(s*s+l*s[0]**2)
                        coeffs.append((vt.T@(inv[:,None]*(u.T@Y))).T); labels.append(f'sensors{q}_ridge{l}')
                coeffs=np.stack(coeffs); errors=np.zeros((len(coeffs),U))
                conditioning={str(q):{'singular_values':np.linalg.svd(np.concatenate(earlyH[q]),compute_uv=False).tolist()} for q in counts}
            if coeffs is not None:
                qpred=np.einsum('vci,ij,vcj->vc',coeffs,G,coeffs,optimize=True)
                prednorm.append((j,(np.sqrt(np.maximum(qpred,0))/norm0[None,:U]).tolist()))
                if TS[j]>=8:
                    cross=fn[:U]@bfeatures.T
                    en=np.sum(fn[:U]**2,axis=1)
                    er=np.maximum(en[None,:]-2*np.einsum('vci,ci->vc',coeffs,cross)+qpred,0)/norm0[None,:U]**2
                    errors+=er
                    flin=features(z[N:N+U],p[N:N+U]); err_full+=np.sum((flin-fn[:U])**2,axis=1)/norm0[:U]**2
                    error_samples+=1
        if k==steps: break
        # kick-drift-kick with symmetric exact friction split for separate controls
        friction=np.exp(-gamma[:,None]*dt/2)
        p*=friction; p+=.5*dt*accel(z); z+=dt*p; p+=.5*dt*accel(z); p*=friction
    norms=np.array(norms); energies=np.array(energies); sensorvals={q:np.array(v) for q,v in sensorvals.items()}
    errors=np.sqrt(errors/error_samples); err_full=np.sqrt(err_full/error_samples)
    selected={}; calibration=np.array([i for i,c in enumerate(CASES[:U]) if c['split']=='calibration'])
    for q in counts:
        indices=[i for i,l in enumerate(labels) if l.startswith(f'sensors{q}_')]
        best=min(indices,key=lambda i:float(np.mean(errors[i,calibration])))
        selected[str(q)]={'index':best,'method':labels[best],'calibration_mean_error':float(np.mean(errors[best,calibration])),'candidate_calibration_errors':{labels[i]:float(np.mean(errors[i,calibration])) for i in indices}}
    prediction_traces={l:np.full((801,U),np.nan) for l in ['full_basis','sensors3','sensors7']}
    for j,vals in prednorm:
        a=np.array(vals); prediction_traces['full_basis'][j]=a[0]
        for q in counts: prediction_traces[f'sensors{q}'][j]=a[selected[str(q)]['index']]
    trueevents=events(norms); sensevents={q:events(v) for q,v in sensorvals.items()}
    predictedevents={name:events(v) for name,v in prediction_traces.items()}
    rows=[]
    for i,c in enumerate(CASES):
        row={**c,'n':n,'initial_norm':float(norm0[i]),'min_rho':float(mineq[i]),'energy_drift_max':float(maxdrift[i]),'true_recovery':trueevents[i],
             'min_state_norm_tge1':float(norms[20:,i].min()),'final_state_norm':float(norms[-1,i]),
             'sensor_recovery':{str(q):sensevents[q][i] for q in counts}}
        if i<U:
            row['forecast_error']={'full':float(err_full[i]),'full_basis':float(errors[0,i]),**{f'sensors{q}':float(errors[selected[str(q)]['index'],i]) for q in counts}}
            row['forecast_recovery']={name:predictedevents[name][i] for name in prediction_traces}
        rows.append(row)
    result={'n':n,'dt':dt,'steps':steps,'sample_time_max_error':float(np.max(np.abs(ix*dt-TS))),'sensor_window_actual_end':float(ix[20]*dt),'selected':selected,'conditioning':conditioning,'rows':rows,'seconds':time.monotonic()-clock}
    traces={'times':TS,'state':norms,'energy':energies,**{f'sensor{q}':v for q,v in sensorvals.items()},**{f'pred_{name}':v for name,v in prediction_traces.items()}}
    np.savez_compressed(ROOT/f'traces_{n}.npz',**traces)
    (ROOT/f'results_{n}.json').write_text(json.dumps(result,indent=2))
    held=[x for x in rows if x['split']=='heldout']; controls=[x for x in rows if x['split']=='damped_control']
    print(json.dumps({'grid':n,'seconds':result['seconds'],'heldout':len(held),'recovery':sum(x['true_recovery'] is not None for x in held),'controls_recovery':sum(x['true_recovery'] is not None for x in controls),
                      'apparent_sensor_recovery':{str(q):sum(x['sensor_recovery'][str(q)] is not None for x in held) for q in counts},
                      'mean_forecast_error':{name:float(np.mean([x['forecast_error'][name] for x in held])) for name in ['full','full_basis','sensors3','sensors7']},'selected':selected}),flush=True)

if __name__=='__main__':
    for n in PROTOCOL['grids']: run(n)
