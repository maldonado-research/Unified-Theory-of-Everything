# Python reference for the spherical pulse

This edition includes the Python calculation behind the [earlier JavaScript comparison](TRANSFER.md). The [original guide](00_READ_FIRST.md) records the state of the project at that point. The [next study](../return_wave/00_READ_FIRST.md) replaces the later vacuum continuation with a moving dust interface.

- [Transfer solver](transfer.py) and [reference data](PYTHON_REFERENCE.json) use DOP853 with 12, 24 and 40 Chebyshev intervals. The finest run changes the retarded span from 0.90 to 0.97. The receiver equations are factored out for use by the dust calculation. The two solvers share the wall physics.
- [Controls](controls.py) compare the uniform tangent against paired nonlinear launches, test six onset coefficients and trace the first marker ray.
- The seven short scripts check [symmetry](check_symmetry.py), [activation](check_marker.py), [the angular extremum](check_related.py), [oscillator records](check_reach.py), [conditioning](check_condition.py), [spatial rates](check_rate.py) and [finite mismatch](check_robust.py). The [conditioning note](CONDITION.md) explains why small errors in separate oscillator measurements can defeat the exact test.
- The [literature](SOURCES.json) and [project](INVENTORY.json) inventories record the earlier scan. The later [source comparison](../return_wave/SOURCES.md) includes the dust and moving interface literature.

Run `python controls.py` and `python transfer.py` from here, or use `python verify.py --full` from the repository root. The original `node bounds.mjs` and `node transfer.mjs` remain separate standalone calculations. All checks support reproducibility of specified calculations only.
