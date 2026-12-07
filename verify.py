"""Reproduce exact examples. Run python verify.py from any directory."""
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
import csv
import json

ROOT = Path(__file__).resolve().parent

def distance_from_fixed(v, w, lo, hi):
    """Minimize max_k |v_k-t*w_k| on a closed interval using rational breakpoints."""
    lines = [(sign*a, -sign*b) for a,b in zip(v,w) for sign in (1,-1)]
    points = {lo, hi}
    for (a,b),(c,d) in combinations(lines,2):
        if b != d:
            t = (a-c)/(d-b)
            if lo <= t <= hi:
                points.add(t)
    return min((max(abs(a-t*b) for a,b in zip(v,w)),t) for t in points)

def segment_distance(v, w, lo=F(1), hi=F(3,2)):
    """Both intensities share [lo,hi]. Joint rescaling makes one minimizer equal lo."""
    assert len(v)==len(w) and v and 0 < lo <= hi
    d1,t1 = distance_from_fixed(v,w,F(1),hi/lo)
    d2,t2 = distance_from_fixed(w,v,F(1),hi/lo)
    return min((lo*d1,lo,lo*t1),(lo*d2,lo*t2,lo))

def candidates(y, columns, eps, lo=F(1), hi=F(3,2)):
    """Return compatible amplitudes, including exact equality at an error bound."""
    if eps < 0 or not 0 < lo <= hi:
        raise ValueError("invalid error or intensity band")
    keep={}
    for j,v in enumerate(columns):
        lower,upper = lo,hi
        for value,g in zip(y,v,strict=True):
            if g<0:
                raise ValueError("nonnegative fundamental matrix required")
            if g==0:
                if abs(value)>eps:
                    break
                continue
            lower=max(lower,(value-eps)/g)
            upper=min(upper,(value+eps)/g)
            if lower>upper:
                break
        else:
            keep[j]=(lower,upper)
    return keep

def star_columns(probs, monitored):
    return [(p, *(F(k==j) for k in monitored)) for j,p in enumerate(probs)]

def min_monitor_set(probs, lo, hi, eps):
    if not lo>2*eps:
        raise ValueError("leaf coordinate cannot guarantee separation")
    intervals=sorted((hi*p+eps,lo*p-eps,j) for j,p in enumerate(probs))
    last=None
    excluded=set()
    for right,left,j in intervals:
        if last is None or left>last:
            last=right
            excluded.add(j)
    return set(range(len(probs)))-excluded

def exact_solve(M,v):
    aug=[list(row)+[b] for row,b in zip(M,v,strict=True)]
    n=len(aug)
    for i in range(n):
        k=next(k for k in range(i,n) if aug[k][i])
        aug[k],aug[i]=aug[i],aug[k]
        aug[i]=[x/aug[i][i] for x in aug[i]]
        for k in range(n):
            if k!=i:
                factor=aug[k][i]
                aug[k]=[a-factor*b for a,b in zip(aug[k],aug[i])]
    return [r[-1] for r in aug]

def fundamental(P,v):
    M=[[F(i==j)-p for j,p in enumerate(row)] for i,row in enumerate(P)]
    return exact_solve(M,v)

def mean(P,a,b,u):
    return fundamental(P,[x/u+y/u**2 for x,y in zip(a,b,strict=True)])

def contrast(h1,hc,c):
    if c==1:
        raise ValueError("levels must differ")
    return [(c*x-c*c*y)/(c-1) for x,y in zip(h1,hc,strict=True)]

def main():
    import scipy
    from scipy.optimize import linprog
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    checks=[]
    def check(name, passed, detail):
        if not passed:
            raise AssertionError((name,detail))
        checks.append(dict(case=name, result="PASS", detail=detail))

    P=[[F(0),F(1,2),F(1,4)],[F(0),F(0),F(0)],[F(0),F(0),F(0)]]
    a=[F(2),F(3),F(5)]; b=[F(0),F(4,3),F(0)]; c=F(2)
    B=contrast(mean(P,a,b,F(1)),mean(P,a,b,c),c)
    check("two-level reconstruction",B==fundamental(P,b)==[F(2,3),F(4,3),F(0)],str(list(map(str,B))))
    v=[(F(1,2),),(F(1,4),)]
    d,aa,bb=segment_distance(*v)
    check("collinear calibrated separation",(d,aa,bb)==(F(1,8),F(1),F(3,2)),f"distance={d}, witness=({aa},{bb})")
    eps=d/2; y=[F(7,16)]
    check("closed-boundary collision",set(candidates(y,v,eps))=={0,1},f"common observation={y[0]}, E={eps}")
    check("just below boundary",list(candidates([F(1,2)-eps+F(1,1024)],v,eps-F(1,1024)))==[0],"E=63/1024")
    check("wide-calibration counterexample",segment_distance(*v,lo=F(1),hi=F(2))[0]==0,"[1,2] restores exact overlap")
    check("unreachable and impossible readings",set(candidates([F(0)],[(F(0),),*v],F(0)))=={0} and not candidates([F(-1)],v,F(0)),"zero row and empty candidate set")
    equal_rejected=False
    try: contrast([F(1)],[F(1)],F(1))
    except ValueError: equal_rejected=True
    check("singular intervention",equal_rejected,"u=1=c refused")
    P2=[[F(0),F(0)],[F(0),F(0)]]
    P1=[[F(0),F(1,4)],[F(0),F(0)]]
    false=contrast(mean(P1,[F(1)]*2,[F(0)]*2,F(1)),mean(P2,[F(1)]*2,[F(0)]*2,F(2)),F(2))
    check("routing-change false positive",false[0]==F(1,2),"b=0 everywhere; apparent B_hub=1/2")

    probs=[F(k,32) for k in (1,2,3,5,8,10)]
    lo,hi,noise=F(1),F(3,2),F(1,64)
    selected=min_monitor_set(probs,lo,hi,noise)
    designs=[]
    for k in range(len(probs)+1):
        for monitors in combinations(range(len(probs)),k):
            cols=star_columns(probs,monitors)
            radii=[segment_distance(cols[i],cols[j],lo,hi)[0]/2 for i,j in combinations(range(len(cols)),2)]
            radius=min(radii)
            designs.append(dict(monitored=",".join(str(j+1) for j in monitors) or "none",number=k,critical_noise=str(radius),separates_at_1_over_64=(noise<radius)))
    safe=[x for x in designs if x["separates_at_1_over_64"]]
    optimal=min(x["number"] for x in safe)
    check("star exact exhaustive optimum",selected=={1,3,5} and optimal==3 and any(r["monitored"]=="2,4,6" for r in safe),"64 subsets; hub + leaves 2,4,6; minimum of three additional leaves")
    with (ROOT/"designs.csv").open("w",newline="") as f:
        out=csv.DictWriter(f,fieldnames=designs[0]);out.writeheader();out.writerows(designs)

    # A cyclic graph exercises the exact solver independently of the star formula.
    Q=[[F(0),F(1,3),F(1,4),F(0)],
       [F(1,5),F(0),F(1,4),F(1,4)],
       [F(0),F(1,3),F(0),F(1,4)],
       [F(1,4),F(0),F(1,4),F(0)]]
    G=[fundamental(Q,[F(k==j) for k in range(4)]) for j in range(4)]
    trials=0; maxerr=0.0
    for k in range(1,5):
        for sensors in combinations(range(4),k):
            for i,j in combinations(range(4),2):
                x=tuple(G[i][s] for s in sensors); z=tuple(G[j][s] for s in sensors)
                d,ai,aj=segment_distance(x,z)
                assert max(abs(ai*xx-aj*zz) for xx,zz in zip(x,z))==d
                A=[]
                for u,w in zip(x,z):
                    A.extend([[float(u),-float(w),-1],[-float(u),float(w),-1]])
                sol=linprog([0,0,1],A_ub=A,b_ub=[0]*len(A),bounds=[(1,1.5),(1,1.5),(0,None)],method="highs")
                assert sol.success
                maxerr=max(maxerr,abs(float(d)-sol.fun))
                trials+=1
    check("exact versus independent linear program",trials==90 and maxerr<1e-10,f"{trials} comparisons; maximum absolute discrepancy {maxerr:.3g}")
    # End-to-end sharp error transfer for the contrast.
    e1,ec=F(1,100),F(1,200)
    got=contrast([e1],[-ec],F(2))[0]
    check("sharp contrast error",got==F(1,25),f"max signed error={got}")
    observed=[F(8),F(7)]; width=F(0)
    check("zero-error inconsistent raw contrast",not candidates(observed,[(F(1),F(0)),(F(0),F(1))],width),"no label accepted")
    caps=[F(1)+F(k,16) for k in range(25)]
    curve=[segment_distance(*v,lo=F(1),hi=u)[0]/2 for u in caps]
    check("amplitude-cap threshold sweep",all(y==max(F(0),F(1,4)-u/8) for u,y in zip(caps,curve)),f"{len(caps)} exact closed-segment distances")
    with (ROOT/"calibration_curve.csv").open("w",newline="") as f:
        out=csv.writer(f);out.writerow(["upper_amplitude","critical_noise"])
        out.writerows(zip(caps,curve))
    # Independently estimate a single fixed P. Both laboratory levels still use the same true P.
    estimated=[[F(0),F(1,4)],[F(1,4),F(0)]]
    truth=[[F(0),F(3,10)],[F(1,4),F(0)]]
    ones=[F(1),F(1)]
    K=max(fundamental(estimated,ones))
    delta=F(1,20)
    perturbation_bound=hi*delta*K*K/(1-delta*K)
    largest=F(0)
    for j in range(2):
        vj=[hi*F(i==j) for i in range(2)]
        largest=max(largest,max(abs(a-b) for a,b in zip(fundamental(estimated,vj),fundamental(truth,vj))))
    check("fixed routing matrix uncertainty",K==F(4,3) and largest<=perturbation_bound,f"actual={largest}; sufficient bound={perturbation_bound}")

    with (ROOT/"tests.csv").open("w",newline="") as f:
        out=csv.DictWriter(f,fieldnames=checks[0]);out.writeheader();out.writerows(checks)
    summary={"tests":len(checks),"passed":len(checks),"scipy":scipy.__version__,"designs":len(designs),"minimum_extra_leaves":optimal,"one_optimum":[j+1 for j in sorted(selected)],"number_optimal_designs":sum(r["number"]==optimal for r in safe),"LP_count":trials,"maximum_LP_difference":maxerr}
    (ROOT/"summary.json").write_text(json.dumps(summary,indent=2)+"\n")
    fig,ax=plt.subplots(figsize=(7.7,3.0),layout="constrained")
    for j,p in enumerate(probs):
        y=j+1; color="#135e75" if j not in selected else "#9a4628"
        ax.plot([float(lo*p-noise),float(hi*p+noise)],[y,y],color=color,alpha=.25,lw=8,solid_capstyle="butt")
        ax.plot([float(lo*p),float(hi*p)],[y,y],color=color,lw=2.8,solid_capstyle="butt")
    ax.set_yticks(range(1,7),[f"Leaf {i}" for i in range(1,7)])
    ax.set_xlabel("Hub contrast (time units)");ax.invert_yaxis();ax.grid(axis="x",alpha=.2)
    for side in ("top","right","left"): ax.spines[side].set_visible(False)
    ax.tick_params(axis="y",length=0)
    fig.savefig(ROOT/"source_design.png",dpi=210,facecolor="white")
    fig,ax=plt.subplots(figsize=(7.6,1.65),layout="constrained")
    xf=list(map(float,caps));yf=list(map(float,curve))
    ax.fill_between(xf,0,yf,color="#c0dedc")
    ax.plot(xf,yf,color="#12586a",lw=2)
    ax.plot([1.5],[1/16],"o",color="#9a4628",markersize=5)
    ax.set(xlabel="Calibrated upper amplitude U  (lower amplitude L = 1)",ylabel="Critical noise",xlim=(1,2.5),ylim=(0,.142))
    ax.set_yticks([0,1/16,1/8],["0","1/16","1/8"])
    ax.spines[["top","right"]].set_visible(False)
    fig.savefig(ROOT/"amplitude_threshold.png",dpi=210,facecolor="white")
    print(json.dumps(summary,indent=2))
if __name__=="__main__":
    main()
