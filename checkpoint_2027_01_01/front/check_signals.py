"""Reproduce and refine both tables, then audit calibration using decimal inputs."""
import csv
from decimal import Decimal, localcontext
from pathlib import Path

import numpy as np

import geometry
import signals


def read(name, columns):
    with Path(__file__).with_name(name).open(encoding='utf-8') as src:
        rows = csv.reader(src)
        assert next(rows) == columns
        data = [tuple(map(Decimal, row)) for row in rows]
    assert len(data) == 40 and all(len(row) == len(columns) for row in data)
    assert all(row[0] == 1+Decimal(i)/200 for i, row in enumerate(data, 1))
    return data


def compare(table, computed):
    saved = np.array(table, dtype=float)
    assert computed.shape == saved.shape
    active = saved != 0
    assert np.all(computed[~active] == 0)
    return np.max(np.abs(computed[active]/saved[active]-1))


def calibration(rows):
    ratios, far, independent, mix = [], [], [], []
    for i, (_, _, _, b1, b2, d1, d2, f1, f2, recorded) in enumerate(rows, 1):
        assert b1 > b2 > 0 and b1+d1 > b2+d2 > 0
        c = b2/b1
        matched = d2-c*d1
        physical = (b2+d2)-c*(b1+d1)
        assert abs(matched-physical) < Decimal('1e-68')
        # Simulate two readings with a common, unknown nonzero gain.
        gain = Decimal('3.71')
        r0 = (gain*b2)/(gain*b1)
        r1 = (gain*(b2+d2))/(gain*(b1+d1))
        gap = r1-r0
        if i == 40:
            assert d1 == d2 == f1 == f2 == recorded == 0
            break
        assert abs(recorded/gap-1) < Decimal('1e-12')
        assert abs(matched/(b1+d1)-gap) < Decimal('1e-68')
        assert abs((f2-c*f1)/(f1/d1*matched)-1) < Decimal('1e-12')
        # Independent fractional gain errors on each reading. At the threshold
        # the high endpoint for the smaller ratio meets the low endpoint for the larger.
        eta = abs(gap)/(r0.sqrt()+r1.sqrt())**2
        stretch = (1+eta)/(1-eta)
        assert abs(min(r0, r1)*stretch-max(r0, r1)/stretch) < Decimal('1e-68')
        # Unknown absolute error in the coefficient of a1 in the combined launch.
        tol = abs(matched)/(2*b1+d1)
        assert abs(abs(matched)-tol*(b1+b1+d1)) < Decimal('1e-68')
        ratios.append(abs(gap))
        far.append(abs(f2-c*f1))
        independent.append(eta)
        mix.append(tol)
        if i in (1, 5, 36):
            print(f'Row {i}: c={c:.12g}, matched={matched:.9g}, far={f2-c*f1:.9g}, '
                  f'gain limit={eta:.9g}, mixing limit={tol:.9g}')
    assert len(ratios) == 39
    assert ratios.index(max(ratios)) == independent.index(max(independent)) == 0
    assert far.index(max(far)) == 5
    assert Decimal('2.3237e-11') < independent[0] < Decimal('2.3239e-11')
    assert Decimal('5.6812e-12') < mix[0] < Decimal('5.6813e-12')


def run():
    with localcontext() as ctx:
        ctx.prec = 80
        front = read('front.csv', signals.columns)
        geo = read('geometry.csv', 'x r core_fraction baseline_I change_I relative_change_I far_tide'.split())
        calibration(front)
    for step, tol, n in ((1/256, 5e-13, 72), (1/512, 1e-13, 108), (1/1024, 5e-14, 144)):
        material = signals.data(step, tol, n)
        curvature = geometry.values(step, tol, n)
        errors = compare(front, material), compare(geo, curvature)
        print(f'Step {step:g}, order {n}, max relative errors {errors[0]:.5g}, {errors[1]:.5g}')
        assert max(errors) < 1e-10
        assert np.allclose(material[:, :3], curvature[:, :3], rtol=1e-13, atol=0)
        assert list(np.flatnonzero(material[:-1, 5]*material[1:, 5] < 0)+1) == [2, 15]
        assert list(np.flatnonzero(material[:-1, 6]*material[1:, 6] < 0)+1) == [3, 19]
        assert np.argmax(abs(curvature[:, 6])) == 4


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    run()
