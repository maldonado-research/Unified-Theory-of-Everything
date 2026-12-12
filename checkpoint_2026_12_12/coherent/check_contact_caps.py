"""Verify that the thermal contact preparations lie between actual launches."""
from pathlib import Path
import json

import numpy as np

from check_contact import peak
from receiver_independent import launch, release


def verify(row, caps):
    factor = row['factor']
    runs = launch(factor, caps)
    fractions = np.array([1e6*r['S']/r['E'] for r in runs.values()])
    assert np.all(np.diff(fractions) < 0)
    for cap in caps:
        for key in ('a', 'H', 'mu', 'e'):
            assert abs(runs[cap][key]-row[key]) < 1e-10

    # Use maxima on the close pair to resolve turns too narrow to rely
    # on H=0 event detection alone. Reintegrate wider probes with Radau.
    low, high = caps[1:-1]
    def maxima(fine):
        return np.array([peak(runs[low], fractions[1], fine)[1],
                         peak(runs[high], fractions[2], fine)[1]])

    coarse, fine = maxima(False), maxima(True)
    assert fine[0] > 5e-10 and fine[1] < -5e-10
    np.testing.assert_allclose(coarse, fine, rtol=0., atol=1e-10)
    print(factor, 'contact bracket', low, high, 'H maxima', fine)
    for cap, expected in zip((caps[0], caps[-1]), ('temporary', 'failed')):
        probe = release(runs[cap], 'thermal')
        assert probe['status'] == expected
        print(factor, cap, expected, probe['turn'], probe['stop'])


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run with assertions enabled')
    data = json.loads(Path(__file__).with_name('RECEIVER.json').read_text())
    for f, caps in ((0, [463.98, 464.004, 464.005, 464.03]),
                    (1, [536.25, 536.278, 536.279, 536.30])):
        verify(next(v for v in data['launches'] if v['factor'] == f), caps)
    print('PASS  thermal contacts bracketed in the capped launch family')
