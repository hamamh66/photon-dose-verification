"""Photon-dose audit. Run from an empty working directory. Python 3.10+, NumPy."""
from pathlib import Path
import csv, math, itertools
import numpy as np
h,c,NA=6.626e-34,3e8,6.02e23 # printed constants for comparability
# case, nm, mean irradiance (mW/cm2) or total mW if area is None,
# area cm2, seconds, micromoles, reported photons, reported yield %
rows=[('Meng',w,I,9.07,7200,n,float(f"{N}e19"),None) for w,I,n,N in [
 (365,45,3.521,5.417),(420,18,2.254,2.546),(500,14,2.781,2.248),
 (590,10,2.711,1.927),(660,16,2.722,2.346),(1200,10,.483,1.065)]]
rows += [('T.Li',w,P,None,3600,n,float(f"{N}e19"),y) for w,P,n,N,y in [
 (365,8.6,9.23,5.68,19.57),(420,13.1,5.68,9.96,6.84),(475,18.4,2.82,15.8,2.65),
 (550,20.3,.8,20.2,.48),(650,16.5,.17,19.4,.09)]]
rows += [('Ma',420,7.89,28.3,14400,1756,6.79e21,31.14)]
rows += [('J.Li',w,25.4,None,3600,n,1.9472e20 if w==420 else None,y) for w,n,y in
 [(420,2.06,2.48),(450,1.21,1.45),(500,.56,.60),(600,.45,.54),(700,.27,.32)]]
rows += [('Zhou',380,19.1,19.625,21600,5064.2,1.55e22,39.33),('Zhou',420,19.1,19.625,21600,4262.8,1.71e22,30.)]
for label,amount,yields in [('Arif',[18.18,9.22,2.76,1.42],[22.,7.9,1.6,.9]),('Xu',[2.26,1.13,.54,.38],[2.73,.97,.42,.36])]:
    rows += [(label,w,P,None,3600,n,N,y) for w,P,n,N,y in zip([420,475,550,650],[13.1,18.4,20.3,16.5],amount,[9.96e19,1.58e20,2.02e20,1.94e20],yields)]
def save(name,header,values):
    with open(name+'.csv','w',newline='',encoding='utf-8') as f:
        out=csv.writer(f);out.writerow(header.split());out.writerows(values)
def evaluate(row):
    case,w,I,A,t,n,N,y=row
    assert all(x is None or x>0 for x in row[1:])
    P=I*(A or 1)
    D=P*t*w*1e-12/(h*c)
    B=200*n*1e-6*NA
    r=D/N if N else None
    return [case,w,P,D,r,B/D,B/N if N else None,P/r if N else None,
            A/r if A and N else None,B/y if y else None,D*y/B if y else None,
            P*t*1e-3/n]
def fit(r):
    a,b=min(r),max(r)
    return math.sqrt(a*b), math.sqrt(b/a)
def intersect(boxes):
    lo=max(x for x,y in boxes);hi=min(y for x,y in boxes)
    return lo,hi,math.sqrt(max(1,lo/hi)),max(sum(l<=x<=u for l,u in boxes) for x,y in boxes)
def bounds(row,di=.05,da=.05,dt=.01,dw=2,dn=.005):
    w=row[1]; r=evaluate(row)[4]
    assert r and 0<=dw<w and all(0<=v<1 for v in [di,da,dt,dn])
    if row[3] is None: da=0
    return tuple(r*(1+s*di)*(1+s*da)*(1+s*dt)*(1+s*dw/w)/(1-s*dn) for s in [-1,1])
results=list(map(evaluate,rows))
ratios=np.array([v[4] for v in results[:6]])
def tables():
    save('inputs','case nm irradiance_or_total_mW area_cm2 seconds product_umol count yield_pct',rows)
    save('audit','case nm power_mW dose ratio yield_dose_pct yield_count_pct implied_mW implied_cm2 yield_implied_count yield_implied_ratio J_per_umol',results)
    for v in results:print(v[0],*[round(x,6) if x and x<1e10 else x for x in v[1:]])
    for group in [rows[:6],rows[:4],rows[6:11]]:
        R=[evaluate(x)[4] for x in group]
        print(group[0][0],len(group),'fit, factor',fit(R),'bounds, factor, support',intersect(list(map(bounds,group))))
    save('intervals','case nm low high',[[*x[:2],*bounds(x)] for x in rows if x[6]])
    changes=[]
    for i,j in itertools.combinations(range(6),2):
        a,b=results[i],results[j]
        changes.append([a[1],b[1],a[6]/b[6],a[5]/b[5],(a[6]-b[6])*(a[5]-b[5])<0])
    save('rankings','nm1 nm2 count_yield_ratio dose_yield_ratio reversal',changes)
    print('reversals',[x for x in changes if x[-1]])
    print('direct shared area',intersect([bounds(x,da=0) for x in rows[:6]]))
    print('yield-implied',fit([x[10] for x in results[12:17]]))
    print('5% residual factor',intersect([(x/1.05,x*1.05) for x in ratios]))
tables()
# Independent log-errors for irradiance, area, time, effective wavelength and count.
# The same noise draws are used across alternatives for paired comparisons.
def experiments(m=100000):
    rng=np.random.default_rng(260529)
    z=rng.standard_normal((m,6,5))@np.array([.05,.05,.01,.005,-.005])
    shared=.20*rng.standard_normal((m,1))
    sd=math.sqrt(2*.05**2+.01**2+2*.005**2)
    # CDF of the six-normal range via quadrature
    from statistics import NormalDist
    phi=NormalDist()
    def prob(x,d=0):
        mu=[0]*5+[d]
        grid=np.linspace(-10,10,4001)
        def term(t,a):
            q=phi.cdf(t+x)-phi.cdf(t)
            b=phi.cdf(t+x-a)-phi.cdf(t-a)
            return 5*phi.pdf(t)*q**4*b+phi.pdf(t-a)*q**5
        return float(np.trapezoid([term(t,d) for t in grid],grid))
    low,high=0,8
    for _ in range(32):
        mid=(low+high)/2
        if prob(mid)<.95:low=mid
        else:high=mid
    limit=high*sd
    print("critical",high)
    runs=[]
    for factor in [1,1.15,1.25,1.35,1.5,2,'Meng']:
        v=np.log(ratios) if factor=='Meng' else np.log([1]*5+[factor])
        f=np.ptp(z+shared+v,axis=1)
        assert np.allclose(f,np.ptp(z+v,axis=1))
        k=int((f>limit).sum())
        p=k/m
        margin=1.96*math.sqrt(p*(1-p)/m+1.96**2/(4*m*m))/(1+1.96**2/m)
        center=(p+1.96**2/(2*m))/(1+1.96**2/m)
        theory=None if factor=="Meng" else 1-prob(high,math.log(factor)/sd)
        runs.append([factor,k,m,p,max(0,center-margin),min(1,center+margin),*np.quantile(np.exp(f/2),[.025,.5,.975]),theory])
    print('sd and threshold',sd,limit,'runs',runs)
    save('simulation','factor flags trials frequency Wilson_low Wilson_high F025 median F975 theory',runs)
    return runs
runs=experiments()
def check():
    # Deterministic invariance tests, nested intervals, touching boundaries, inverse units
    assert intersect([(1,2),(2,3)])==(2,2,1,2)
    assert intersect([(1,7),(2,3),(4,5)])[3]==2
    assert np.isclose(fit(100*ratios)[1],fit(ratios)[1])
    assert np.isclose(fit([3])[1],1)
    assert max(abs(x[4]-1) for x in results[6:13])<.01
    for row,v in zip(rows,results):
        if row[6]:assert np.isclose(v[7]*1e-12*row[1]*row[4]/(h*c),row[6])
    # Exposure-dose ordering under shared area/time and fixed product
    for d in [.05,.10]:
        print('minimum 420/660 yield ratio',results[1][5]/results[4][5]*(1-d)/(1+d)*(658/660)*(420/422))
    print('All checks passed.')
check()
# Minimum wavelength dependence of a feasible response curve in log-log space
def drift(group,box=True):
    spans=[bounds(row) if box else [evaluate(row)[4]]*2 for row in group]
    x=np.log([row[1] for row in group])
    assert len(set(x))==len(x) and len(group)>1
    k,i,j=max((max(0,math.log(spans[i][0]/spans[j][1]))/abs(x[i]-x[j]),i,j)
              for i,j in itertools.permutations(range(len(group)),2))
    curve=[max(math.log(low)-k*abs(y-x[q]) for q,(low,high) in enumerate(spans)) for y in x]
    assert all(l*(1-1e-12)<=math.exp(y)<=u*(1+1e-12) for y,(l,u) in zip(curve,spans))
    return [k,group[i][1] if k else None,group[j][1] if k else None]
slopes=[[g[0][0],mode,*drift(g,mode=='bounded')] for g in (rows[:6],rows[6:11]) for mode in ('nominal','bounded')]
save('drift','study mode slope high_nm low_nm',slopes)
print(slopes)
# Case-specific checks using eV, seconds, cm and kelvin.
b=8.617333262e-5*298
gap=.499
lam=math.hypot(gap,b)-b
coupling=.051*1.239841984e-4
rate=2*math.pi*coupling**2/(6.582119569e-16*math.sqrt(4*math.pi*lam*b))*math.exp(-(lam-gap)**2/(4*lam*b))
print('Water transmission, max triplet eV, reorganization eV, rate /s, required coupling cm^-1')
print(math.exp(-1.04*20/9.07),1239.841984/1200-gap,lam,rate,.051/math.sqrt(rate*118.9e-12))

# Exact robust choices under a bounded calibration slope.
# Correction multiplies the central printed photon count. Use nominal wavelengths
# for the radiant energy proxy; no claim about an unknown broadband spectrum.
def certificate(group,S,box=None):
    lo,hi=np.log(np.array(box if box is not None else [bounds(row) for row in group])).T
    x=np.log([row[1] for row in group])
    if S<0 or np.any(lo>hi): raise ValueError('Invalid uncertainty set')
    W=S*np.abs(x[:,None]-x)
    A=np.max(lo[:,None]-W,axis=0)
    B=np.min(hi[:,None]+W,axis=0)
    if np.any(A>B+1e-10): raise ValueError('Slope cap is infeasible')
    # H[i,j] = max(f_i - f_j). Compare analytic formula to shortest paths.
    H=np.minimum(W,B[:,None]-A[None,:])
    n=len(group)
    M=np.zeros((n+1,n+1))
    M[:-1,:-1]=W
    M[-1,:-1]=hi
    M[:-1,-1]=-lo
    for k in range(n+1):M=np.minimum(M,M[:,k,None]+M[None,k,:])
    assert np.allclose(H,M[:-1,:-1].T,atol=1e-10)
    for j in range(n):
        witness=np.minimum(B,A[j]+W[:,j])
        assert np.all(witness>=lo-1e-9) and np.all(witness<=hi+1e-9)
        assert np.all(abs(witness[:,None]-witness)<=W+1e-9)
        assert np.allclose(witness-witness[j],H[:,j],atol=1e-9)
    return H
def choices(group,S,alpha=0,eff=None,box=None):
    # alpha=0 photon cost, 1 radiant energy per product. eff = delivery efficiency
    H=certificate(group,S,box)
    lam=np.array([r[1] for r in group])
    costs=np.array([r[6]/r[5] for r in group])*(lam/420.)**(-alpha)
    if eff is not None: costs=costs/np.array(eff)
    worst=np.exp(H)*costs[:,None]/costs
    return worst,worst.max(axis=1)
def run_choices():
    base=rows[:6]
    s=drift(base)[0]
    output=[]; pairs=[]
    for group in [base,rows[6:11],rows[17:19],rows[19:23],rows[23:27]]:
        for S in sorted(set([float(drift(group)[0]),2.,4.,100.])):
            for alpha in [0,1]:
                W,R=choices(group,S,alpha)
                for i,row in enumerate(group):
                    output.append([row[0],S,alpha,row[1],R[i],group[R.argmin()][1],group[R.argmax()][1]])
                    for j,r in enumerate(group):
                        if i!=j:pairs.append([row[0],S,alpha,row[1],r[1],1/W[j,i],W[i,j]])
                if group is base:print('S, alpha, regret, 420/660 cost bounds',S,alpha,np.round(R,5),1/W[4,1],W[1,4])
    save('choices','study slope alpha nm regret minimax_nm largest_regret_nm',output)
    save('pairs','study slope alpha nm1 nm2 lower_cost_ratio upper_cost_ratio',pairs)
    for i,j in [(4,1),(3,2),(3,4)]:
        W,_=choices(base,s,1)
        print('efficiency ratio breakpoint',base[i][1],base[j][1],1/W[j,i],W[i,j])
    # randomized feasible boxes, with unequal widths
    rng=np.random.default_rng(47)
    for k in range(1000):
        S=rng.uniform(0,5)
        x=np.log([r[1] for r in base])
        y=rng.uniform(-S,S)*x+rng.normal()
        box=np.exp(np.stack([y-rng.random(6),y+rng.random(6)],axis=1))
        certificate(base,S,box)
    try:certificate(base,s-.0001)
    except ValueError:pass
    else:raise AssertionError('Infeasible slope accepted')
    print('Verified 1000 random feasible boxes and infeasible boundary')
run_choices()
def validate():
    ext=results[6:]
    print('Unique direct comparisons',len(set((r[1],r[2],r[3],r[6]) for r in rows[6:] if r[6])))
    for row,r in zip(rows[6:],ext):
        print(row[0],row[1],round(r[5],5),round(r[4],6) if r[4] else '-',round(100*(r[10]-1),3))
    print('yield ratios within 1% and 5%',*[sum(abs(r[10]-1)<=t for r in ext) for t in [.01,.05]])
    assert len(ext)==21 and sum(r[4]!=None and abs(r[4]-1)<.01 for r in ext)==17
validate()
def assay_margin(group,S,alpha=1):
    W,_=choices(group,S,alpha)
    np.fill_diagonal(W,0)
    m=W.max(axis=1)
    return (1-m)/(1+m)
def sensitivity():
    base=rows[:6];s=drift(base)[0]
    curves=[]
    for cap in [s,2,4,100]:
        for a in [0,1]:
            W,_=choices(base,cap,a)
            for i,delta in enumerate(assay_margin(base,cap,a)):
                w=W[i].copy();w[i]=0
                curves.append([cap,a,base[i][1],base[w.argmax()][1],w.max(),delta])
    save('margin','slope alpha nm limiting_nm worst_vs_others signed_assay_threshold',curves)
    cross=[]
    for i,rate,printed in [(2,27.71,14.84),(3,27.04,16.89),(5,4.43,5.5)]:
        r=base[i];v=results[i]
        cross.append([r[1],rate,printed,r[5],v[6],r[5]/(.1*rate),.2*rate,v[5]*2])
    print('Main text check',cross)
    save('main_text','nm rate_mmol_g_h printed_pct amount_umol Y_count_pct hours_if_matched two_hour_umol one_hour_Y_D_pct',cross)
    d=assay_margin(base,s)[3]
    assert 0<d<.05 and np.isclose(choices(base,s,1)[0][3,2]*(1+d)/(1-d),1)
    print('assay limit',d,'efficiency condition',choices(base,s)[0][3,2])
sensitivity()
def energy_check():
    # Actual energy per recovered micromole under the independent power, area and time box
    E=np.array([r[-1] for r in results[:6]])
    q=(1.05/.95)**2*(1.01/.99)
    rel=E[3]/E*q
    margin=(1-rel)/(1+rel)
    print('Direct energy ratios and margins',rel,margin)
    save('energy','comparator_nm nominal_ratio upper_ratio assay_limit',[[r[1],E[3]/E[i],rel[i],margin[i]] for i,r in enumerate(rows[:6]) if i!=3])
energy_check()
