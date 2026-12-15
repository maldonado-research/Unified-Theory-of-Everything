"""Continue nonzero internal oscillator data in Gaussian time. See PREPARED.md."""
from check_second import evolve
from check_moments import example
import numpy as np

if not __debug__:
    raise RuntimeError("Enable assertions")

# Nonquiet continuation with all three direct spatial and time grids.
rows = []
for m,steps in [(8,32),(12,64),(16,128)]:
    values,events = evolve(m,steps,initial=example)
    assert values[0]>0>values[1]
    np.testing.assert_allclose(values,[6.26332755e-5,-6.22300092e-5,-7.88182138e-5,3.9852759e-12],
                               rtol=2.e-6,atol=0)
    np.testing.assert_allclose(events,[.98511644759,1.01743313568],rtol=0,atol=1.e-9)
    rows.append(np.r_[values,events])
err = abs(rows[2]-rows[1])
assert np.all(err[:4] < np.abs(rows[2][:4])*2.e-7)
assert np.max(err[4:]) < 2.e-11
print("Finest pair, absolute differences",err)
