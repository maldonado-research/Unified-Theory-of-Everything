"""Offline checks of tensor spectral gaps, shell jumps and the public snapshot."""
import json
from pathlib import Path
import re
from fractions import Fraction as Q
from math import comb, isqrt, lcm
from mpmath import mp

if not __debug__:
    raise RuntimeError("Enable checks")


def inventory():
    root = Path(__file__).resolve().parent
    data = json.loads((root/"INVENTORY.json").read_text(encoding="utf8"))
    previous = json.loads((root/"../budget/INVENTORY.json").read_text(encoding="utf8"))
    assert data["comparison_reference"] == "../budget/INVENTORY.json"
    z = data["zenodo"]
    concepts = z["concept_inventory"]
    versions = {n for c in concepts for n in c["versions"]}
    assert len({c["concept"] for c in concepts}) == z["concepts"] == 9
    assert all(c["latest_version"] in c["versions"] for c in concepts)
    assert {c["latest_version"] for c in concepts} == set(z["latest_search"]["versions"])
    assert len(versions) == sum(len(c["versions"]) for c in concepts) == z["versions"] == 213
    for query in (z, z["cross_check"], z["orcid_search"]):
        assert query["versions"] == sum(query["page_lengths"])
        assert query["start_utc"] <= query["end_utc"]
        assert "allversions=true" in query["first_page"]
    assert z["cross_check"]["versions"] == z["versions"]
    who = z["orcid_search"]
    assert z["orcid"] in who["first_page"] and not (who["extra"] or who["missing"])
    assert len(set(z["name_only_matches"])) == 10 and set(z["name_only_matches"]) < versions
    attributed = versions - set(z["name_only_matches"])
    assert len(attributed) == who["versions"] == z["orcid_match_count"] == 203
    prior = {n for c in previous["zenodo"]["concept_inventory"] for n in c["versions"]}
    added = {v["version"] for v in z["added"]}
    assert versions-prior == added == {25399685}
    assert added < attributed and not prior-versions and not z["removed"]
    assert len(data["websites"]) == 4
    for page in data["websites"].values():
        assert re.fullmatch("[a-f0-9]{64}", page["sha256"])
    repos = data["github"]
    assert repos.keys() == previous["github"].keys() and len(repos) == 7
    advances = {"HDblast": 4, "Unified-Theory-of-Everything": 2}
    for name, repo in repos.items():
        assert repo["baseline"] == previous["github"][name]["commit"]
        assert repo["new_commits"] == advances.get(name, 0)
        assert (repo["commit"] == repo["baseline"]) == (name not in advances)
        assert repo["url"].endswith(repo["commit"])
        paths = {f["path"] for f in repo["selected_files"]}
        assert len(paths) == len(repo["selected_files"]) and "README.md" in paths
        for f in repo["selected_files"]:
            assert re.fullmatch("[a-f0-9]{40}", f["git_blob_sha1"])
    print("public snapshot", len(versions), "versions,", len(attributed), "ORCID matches")


def mul(a,b):
    out = [0]*(len(a)+len(b)-1)
    for i,s in enumerate(a):
        for j,t in enumerate(b):
            out[i+j] += s*t
    return out

def data(R,outer):
    """Columns of the cleared tensor equation after endpoint powers are removed."""
    U = R*R
    f = [U,1,-8/U] if outer else [1,U]
    a = sum(f)
    c = [(4-2*j if outer else 2+2*j)*v for j,v in enumerate(f)]
    return mul(f,f),mul(f,c),mul(f,[0,8,0] if outer else [8,0]),U*a

def term(i,outer):
    return -2*(i+2) if outer else 2*(i+1)

def column(data,i,outer,w):
    b,c,k,a = data
    assert len(b)==len(c)==len(k)
    d = term(i,outer)
    return [z-d*d*u-d*v-(a*w*w if j==1 else 0) for j,(u,v,z) in enumerate(zip(b,c,k))]

def candidate(R,outer,w,n=44):
    """Numerical proposal only. Both inequalities are verified from scratch."""
    specs=data(R,outer)
    def to_mp(v):
        return mp.mpf(v.numerator)/v.denominator
    with mp.workdps(90):
        M=mp.matrix(n+1)
        y=mp.matrix(n+1,1)
        y[n]=1
        grid=[(1+mp.cos(mp.pi*(2*j+1)/(2*n)))/2 for j in range(n)]
        for i in range(n+1):
            M[n,i]=1
            coeff=[to_mp(v) for v in column(specs,i,outer,w)]
            for j,x in enumerate(grid):
                M[j,i]=x**i*mp.polyval(coeff[::-1],x)
        p=mp.lu_solve(M,y)
        v=[int(mp.nint(q*10**45)) for q in p]
        return [Q(a,sum(v)) for a in v]

def bounds(poly):
    """Prove strict positivity by Bernstein coefficients and midpoint splits."""
    assert all(isinstance(q,Q) for q in poly)
    n=len(poly)-1
    den = lcm(*(comb(n,j)*q.denominator for j,q in enumerate(poly)))
    a = [q.numerator*(den//(q.denominator*comb(n,j))) for j,q in enumerate(poly)]
    row=[sum(comb(i,j)*a[j] for j in range(i+1)) for i in range(n+1)]
    def certify(B,k):
        if min(B)>0:return 1
        if k==0 or B[0]<=0 or B[-1]<=0:
            raise ValueError("failed to certify strict positivity")
        left,right=[],[]
        while B:
            # Common positive multiplier 2**n for both de Casteljau diagonals.
            left.append(B[0]<<(len(B)-1))
            right.append(B[-1]<<(len(B)-1))
            B=[e+f for e,f in zip(B,B[1:])]
        return certify(left,k-1)+certify(right[::-1],k-1)
    return certify(row,8)

def verify(R,w,x,s,base):
    """s=+1 for the lower comparison and -1 for the upper."""
    W=w-s*Q(1,10**8)
    dt=[]
    for outer,P in enumerate(base):
        p=P.copy()
        if not outer:
            p[0]-=s*Q(1,10**10)
            p[1]+=s*Q(1,10**10)
        assert sum(p)==1
        bounds(p)
        eq=data(R,outer)
        res=[Q(0)]*(len(p)+len(eq[0])-1)
        for i,v in enumerate(p):
            for j,a in enumerate(column(eq,i,outer,W)):
                res[i+j]+=s*v*a
        assert res[0]==0
        bounds(res[1:])
        # Independent conversion from radial derivatives in each physical region.
        for z in (Q(1,3), Q(2,3), Q(1)):
            a=2 if outer else 1
            vals=[v*z**(i+a) for i,v in enumerate(p)]
            h=sum(vals)
            dr=sum(v*term(i,outer) for i,v in enumerate(vals))
            rr=sum(v*term(i,outer)*(term(i,outer)-1) for i,v in enumerate(vals))
            r2=R*R/z if outer else R*R*z
            m=8 if outer else 0
            f=1+r2-m/r2
            df=2*r2+2*m/r2
            A=1+R**2-m/R**2
            op=-f*f*rr-f*(3*f+df)*dr+(8*f-A*r2*W**2)*h
            value=sum(v*z**i for i,v in enumerate(res))
            assert value==s*op*(1 if outer else 1/z)
        dt.append(sum(q*term(i,outer) for i,q in enumerate(p))+6*x)
    # Enclose each radical with error less than 1/B by integer square root.
    B=10**35
    u=R*R
    L=Q(isqrt(int((1+u)*B**2)),B)
    D=Q(isqrt(int((1+u-8/u)*B**2)),B)
    assert L**2<=1+u<(L+Q(1,B))**2
    assert D**2<=1+u-8/u<(D+Q(1,B))**2
    err=(abs(dt[0])+abs(dt[1]))/B
    jump=L*dt[0]-D*dt[1]
    print(float(R),float(x),float(W),float(jump))
    assert s*jump>err


if __name__=='__main__':
    inventory()
    print('R, shear fraction, frequency bound, scaled jump defect')
    for R,x,w in [('1.8',0,'2.975278194031'), ('1.8','0.25','3.020394153994'),
                  ('1.81',0,'2.959888644783'), ('1.81','0.25','3.003740671726')]:
        r,t,w=Q(R),Q(x),Q(w)
        base=[candidate(r,i,w) for i in [0,1]]
        for s in (1,-1):
            verify(r,w,t,s,base)
    print('All four tensor frequency brackets certified')
