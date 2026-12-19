"""Independent master source and local work identity for an AdS5 core."""
from pathlib import Path
import json
import re
from sympy import Function, Rational, cancel, diff, symbols

r, k, T = symbols("r k T")
f, m = 1+r**2, k-3
w = r**2/(3*f)


def scalar_source():
    # Kodama and Ishibashi, hep-th/0308128v4. Their k^2 is k here.
    S, J, tilt, pr, a = [Function(s)(r) for s in ("S", "J", "t", "pr", "a")]
    n, K, y = 3, 1, -r**2
    # (5.43), (C.2) and (C.3) at x=z=0 in their notation.
    US = (-4*(n-2)*(n-4)*m**2*y
          +16*m**3+4*n*(n+2)*K*m**2)
    PS2 = 2*n*(n-4)*m*y-2*m**2-2*n*(n-1)*m*K
    PS3 = -2*(n-2)*m
    V = f*(k+Rational(3,4)-r**2/4)/r**2
    assert cancel(f*US/(16*r**2*m**2)-V) == 0
    St, Srt = -r*f*J, r*S  # both divided by i*omega
    Sr, Srr, ST = -r*tilt/f, r*pr, 2*r**3*a
    bracket = (-m*ST-PS2*St/m-2*n*f*r*diff(St, r)-2*n*r*f*Sr
               +PS3*r*Srt/m+2*r**2*diff(Srt, r)+2*r**2*Srr)
    source = (-2*r**3*f*diff(S, r)-6*r**2*f*diff(f**2*J, r)
              +2*r*k*f**2*J-6*r**2*f*tilt-2*r**3*f*pr+2*m*r**3*f*a)
    assert cancel(f*bracket+source) == 0
    # Sheet restriction. Strip f/(m r^(3/2)) off the Phi source.
    W = f*J/r**2
    L = S+3*r*f*W
    sheet = bracket.subs({tilt:w*S, pr:0, a:0})
    assert cancel(sheet-2*r**3*(diff(L, r)+r*L/f-m*W)) == 0

    # Mukohyama, hep-th/0004067v2, Eq. (54), D=5 and Lambda=-6.
    O = Function("O")(r, T)
    wave = (-diff(O, T, 2)/f+diff(f*diff(O, r), r)
            -3*f*diff(O, r)/r+(1-m/r**2)*O)
    h = O/r**Rational(3,2)
    assert cancel(f*wave-r**Rational(3,2)*(
        -diff(h, T, 2)+f*diff(f*diff(h, r), r)-V*h)) == 0


def local_work():
    O, S, W = [Function(s)(r, T) for s in ("O", "S", "W")]
    L = S+3*r*f*W
    d = -diff(S, r)-3*S/r+k*W
    c = -r**2*diff(W, T, 2)/f-diff(w*S, r)-3*w*S/r
    N = 1/(2*r*m)
    A = -N*(diff(O, T, 2)/f+(r+2/r)*diff(O, r)+(2*m/(3*r**2)-1)*O)
    B = 2*N*(diff(O, T, r)-r*diff(O, T)/f)
    H = N*((m/(3*r**2)-1)*O+f*diff(O, r)/r)
    R = r*(r*diff(O, r)-O)/(3*f)
    stress_work = r**3*(-A*d+B*diff(S, T)/f+3*H*c)
    master_work = k*O/(3*m)*(diff(L, r)+r*L/f-m*W)
    space = r**3*(A-3*w*H)*S+k*O*L/(3*m)
    time = (r**3*B*S/f-3*r**5*(H*diff(W, T)-diff(H, T)*W)/f
            +3*(R*diff(L, T)-diff(R, T)*L)/(2*m))
    defect = stress_work+master_work-diff(space, r)-diff(time, T)
    ddO = f*(f*diff(O, r, 2)-(r+3/r)*diff(O, r)+(1-m/r**2)*O)
    ddS = (k-6)*S/3-3*r*f*diff(W, T, 2)-k*r*f*W
    reduced = defect.xreplace({diff(O, r, T, T):diff(ddO, r),
                               diff(O, T, 2):ddO, diff(S, T, 2):ddS})
    assert cancel(reduced) == 0
    # The stress-side identity must detect a sign error in the master source.
    assert cancel(master_work) != 0


def inventory():
    path = Path(__file__).resolve().parent
    data = json.loads((path/"SOURCES.json").read_text())
    queries = data["queries"]
    ids = [i for q in queries for i in q["primary_ids"]]
    assert all(q["k"] == len(q["primary_ids"]) and q["to"] == data["date_utc"]
               for q in queries)
    pdfs = data["pdfs"]
    cites = set(re.findall(r"https://arxiv\.org/pdf/[a-z0-9./-]+v\d+",
                           (path/"SOURCES.md").read_text()))
    assert cites == {p["url"] for p in pdfs if p["cited"]}
    assert all(re.fullmatch("[0-9a-f]{64}", p["sha256"]) for p in pdfs)
    assert len({p["sha256"] for p in pdfs}) == len(pdfs)
    assert data["counts"] == dict(searches=len(queries), ranked_hits=len(ids),
                                  distinct_primary_ids=len(set(ids)), pdfs=len(pdfs),
                                  cited=len(cites))
    print("Frozen source inventory", data["counts"])


if __name__ == "__main__":
    scalar_source()
    local_work()
    print("Independent source normalization, vacuum potential and local work identity verified.")
    inventory()
