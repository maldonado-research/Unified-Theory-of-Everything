"""Compare blocked causal history with explicit per-mode rotations."""
from memory import History, panel, spectrum, np

rng = np.random.default_rng(37176)
for count in (64,129,2195,4096):
    z,w = spectrum(257)
    mem = rng.normal(size=len(z))+1j*rng.normal(size=len(z))
    direct = mem.copy()
    h = 24./12000
    p = panel(h,z,w)
    history = History(mem,h,count)
    error = 0.
    for _ in range(count):
        error = max(error, np.max(abs(history.sample()-(p.projections[:3]@direct).real)))
        coeff = rng.normal(size=6)*h
        history.update(mem,coeff)
        direct = p.full*direct + coeff@p.modes
    diff = np.max(abs(mem-direct))
    print('steps',count,'maximum sample and final state errors',error,diff)
    assert error < 1.e-8 and diff < 1.e-9
