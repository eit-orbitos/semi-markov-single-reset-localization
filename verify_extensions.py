"""Exact controls for remote sources, null, contamination, routing and sampling."""
import json
from fractions import Fraction as F
from pathlib import Path
from verify import segment_distance

def matmul(a,b):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*b)] for row in a]

def main():
    n=6
    p=[[F(0) for j in range(n)] for i in range(n)]
    p[0][2]=p[1][3]=1
    p[2][4:]=[F(1,2),F(1,4)]
    p[3][4:]=[F(1,4),F(1,2)]
    p2=matmul(p,p)
    assert all(x==0 for row in matmul(p2,p) for x in row)
    g=[tuple(p2[s][j] for s in (0,1)) for j in (4,5)]
    assert all(p[s][j]==0 and p2[s][j]>0 for s in (0,1) for j in (4,5))
    dist,_,_=segment_distance(*g)
    null=min(max(col) for col in g)
    assert dist==F(1,4) and null==F(1,2)
    eps,beta=F(1,16),F(1,16)
    radius=eps+beta*max(max(g[0]),max(g[1]))
    assert radius==F(3,32) and dist>2*radius
    # Expanded null, when every candidate may carry weak background.
    null_radius=eps+beta*max(map(sum,zip(*g)))
    assert null_radius==F(7,64) and null>radius+null_radius
    # At E=L/2, even observing both equal-probability leaves can collide.
    v,w=(F(1,2),1,0),(F(1,2),0,1); y=(F(1,2),)*3
    assert max(abs(i-j) for i,j in zip(v,y))==max(abs(i-j) for i,j in zip(w,y))==F(1,2)
    # Two routing laws have identical splitting at both absorbing targets.
    # Both a direct branch and a detour lead to a fair terminal choice.
    split=lambda mix:tuple(mix*F(1,2)+(1-mix)*F(1,2) for _ in range(2))
    assert split(F(1,3))==split(F(2,3))==(F(1,2),F(1,2))
    # Exp(1) has log mgf for centered samples -t-log(1-t);
    # its Taylor coefficients 1/k <= 1/2 for k>=2 give v=b=1.
    # m=100, x=2 gives epsilon=sqrt(4/100)+2/100=11/50.
    assert F(1,5)**2==F(4,100) and F(1,5)+F(2,100)==F(11,50)
    results=dict(shortest_distance_all_source_candidate_pairs=2,columns=g,pair_distance=dist,
        null_distance=null,active_radius=radius,null_radius=null_radius,
        closed_boundary_collision=y,splitting_counterexample=split(F(1,3)),
        exponential_bernstein_control=F(11,50))
    (Path(__file__).parent/'extension_checks.json').write_text(json.dumps(results,indent=2,default=str)+'\n')
if __name__=='__main__':main()
