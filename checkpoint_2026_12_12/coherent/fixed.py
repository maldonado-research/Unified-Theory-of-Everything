"""One common write and read schedule for the two-template family."""
import json
import sys

import numpy as np

from receiver import HERE, release


def run():
    sources = json.loads((HERE/'RECEIVER.json').read_text())['launches']
    templates = json.loads((HERE/'TEMPLATES.json').read_text())
    assert len(sources) == len(templates['rows']) == 17
    assert templates["one_output_upper"] < .9691 < .97090 < min(r['barrier'] for r in sources)
    assert max(r['capture'] for r in templates['rotated']) < .77
    results = []
    for row, write in zip(sources, templates['rows'], strict=True):
        assert write['factor'] == row['factor']
        np.testing.assert_allclose([row['elapsed'], row['e']*row['a']**4],
                                   [write['cutoff'], write['E_J']], rtol=1e-10, atol=1e-13)
        wait = templates['T']-row['elapsed']
        assert 0 < wait < .002
        # The split is evaluated at T. Before T only total radiation enters
        # the metric. Back-scaling both pieces here yields the same state at T.
        for mode in ('first', 'capture'):
            eta = write[mode]
            assert 0 < eta < 1 and write['z1'] > 0
            data = dict(row, locked=1-eta)
            coarse, result = (release(data, None, 'constant', fine, wait=wait)
                              for fine in (False, True))
            assert coarse['status'] == result['status']
            for key in ('turn', 'turn_radius', 'stop', 'radius', 'H', 'phi'):
                if result[key] is not None:
                    np.testing.assert_allclose(result[key], coarse[key], rtol=2e-6, atol=1e-10)
            if mode == 'capture':
                assert result['status'] == 'expanding'
            elif eta < row['barrier']:
                assert result['turn'] is None
            result['mode'] = mode
            result['fraction'] = eta
            for key in ('seed','cap','slack'):
                del result[key]  # the split at physical cutoff may differ
            results.append(result)
    return results


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError("Keep assertions enabled")
    actual = run()
    path = HERE/'FIXED.json'
    if sys.argv[1:] == ['--write']:
        path.write_text(json.dumps(actual, indent=2, allow_nan=False)+'\n')
    elif not sys.argv[1:]:
        for r, ref in zip(actual, json.loads(path.read_text()), strict=True):
            assert r.keys() == ref.keys()
            for key, v in r.items():
                if isinstance(v, str) or v is None:
                    assert v == ref[key]
                elif key != 'constraint':
                    np.testing.assert_allclose(v, ref[key], rtol=2e-6, atol=1e-10)
    else:
        raise SystemExit('usage: fixed.py [--write]')
    for mode in ('first', 'capture'):
        print(mode, [r['status'] for r in actual if r['mode']==mode])
