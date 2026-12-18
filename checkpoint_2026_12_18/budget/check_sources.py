"""Check the local source record and the vacuum mass derivative in SOURCES.md."""
import json
from pathlib import Path
import re

import numpy as np
import sympy as sp

import pulse

if not __debug__:
    raise RuntimeError("Enable checks")


def references():
    """Check citations and metadata offline. PDF hashes refer to retrieval time."""
    root = Path(__file__).resolve().parent
    record = json.loads((root / "SOURCES.json").read_text(encoding="utf8"))
    note = (root / "SOURCES.md").read_text(encoding="utf8")
    citations = set(re.findall(r"https://arxiv.org/pdf/[^)]+", note))
    pdfs, queries = record["pdfs"], record["queries"]
    assert citations == {p["url"] for p in pdfs if p["cited_in_comparison"]}
    assert len({p["primary_id"] for p in pdfs}) == len(pdfs)
    for p in pdfs:
        url = "https://arxiv.org/pdf/" + p["primary_id"].removeprefix("arxiv:")
        assert re.fullmatch(re.escape(url) + r"v[1-9]\d*", p["url"])
        assert re.fullmatch("[0-9a-f]{64}", p["sha256"])
        assert p["version_date"] and p["title"]
    ids = [key for q in queries for key in q["ranked_ids"]]
    assert all(0 < len(q["ranked_ids"]) <= q["k"] for q in queries)
    assert all(q["to"] == record["date_utc"] for q in queries)
    counts = record["counts"]
    assert counts["searches"] == len(queries)
    assert counts["date_filtered"] == sum("from" in q for q in queries)
    assert counts["ranked_hits"] == len(ids)
    assert counts["distinct_primary_ids"] == len(set(ids))
    assert counts["versioned_pdfs"] == len(pdfs)
    assert counts["cited_in_comparison"] == len(citations)
    assert "https://arxiv.org/pdf/hep-th/0305147v3" in citations
    print("Source metadata and citations agree", counts)


def vacuum():
    # Kodama and Ishibashi, hep-th/0305147v3, (2.15), (3.2)–(3.8).
    # Unit AdS radius, spherical section, M here is twice their mass parameter.
    r, m = sp.symbols("r m", positive=True)
    M = sp.Symbol("M", real=True)
    n, K = 3, 1
    x, y = M/r**(n-1), -r**2
    F = K-x-y
    H = m+n*(n+1)*x/2
    Q = (-(n**3*(n+2)*(n+1)**2*x**2 - 12*n**2*(n+1)*(n-2)*m*x
           + 4*(n-2)*(n-4)*m**2)*y
         + n**4*(n+1)**2*x**3
         + n*(n+1)*(4*(2*n**2-3*n+4)*m + n*(n-2)*(n-4)*(n+1)*K)*x**2
         - 12*n*((n-4)*m + n*(n+1)*(n-2)*K)*m*x
         + 16*m**3 + 4*K*n*(n+2)*m**2)
    V = F*Q/(16*r**2*H**2)
    slope = sp.diff(V, M).subs(M, 0)
    check = (m + (27+19*r**2)/2 + 24*(1+r**2)*(3+r**2)/m)/r**4
    assert check.is_positive and sp.cancel(slope+check) == 0
    assert sp.cancel(V.subs(M, 0) - (1+r**2)*(m+(15-r**2)/4)/r**2) == 0

    # Compare the exact rational function with the two existing implementations.
    fn = sp.lambdify((r, m, M), V, "numpy")
    radii = np.linspace(4.67, 4.70, 31)
    for ell in (2, 3, 20, 60):
        mode = ell*(ell+2)-3
        np.testing.assert_allclose(fn(radii, mode, pulse.rr.MU),
                                   pulse.rr.potential(radii, mode), rtol=2e-14)
    mode = pulse.K-3
    assert mode == 437
    np.testing.assert_allclose(fn(radii, mode, 0),
                               pulse.potential(np.arctan(radii))[0], rtol=2e-14)
    point = {m: mode, r: sp.Rational(469, 100), M: 0}
    v0, dv = float(V.subs(point)), float(slope.subs(point))
    assert abs(v0-455.0386180) < 5e-8 and abs(dv+1.4282576) < 5e-8
    print("Vacuum potential and fixed-radius derivative at zero mass", v0, dv)


if __name__ == "__main__":
    references()
    vacuum()
