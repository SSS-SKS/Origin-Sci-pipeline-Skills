# Paired XPS in Origin

Preserve the approved page. Use one scale and offset per spectrum. Pair each component with its shifted baseline immediately after it.

```python
def shade(op, p, color):
    c, white = op.ocolor(color), op.ocolor("#FFFFFF")
    p.color = color
    p.set_cmd("-pf 1", "-pfv 9", "-pfm 3", "-p2fm 3",
              f"-pfb {c}", f"-p2fb {c}", f"-pff {white}", f"-p2ff {white}", "-w 650")
    p.transparency = 24
```

## Editable vertical guide

Match only equivalent branches. Keep measured centers in a separate table. A shared reference is a visual aid. Use the approved reference or the mean of the two centers.

```python
import numpy as np

def guide(pair, reference=None):
    if len(pair) != 2:
        raise ValueError("Two spectra required")
    x = float(np.mean([r[0] for r in pair]) if reference is None else reference)
    heights = []
    for center, energy, displayed in pair:
        a, b = np.asarray(energy, float), np.asarray(displayed, float)
        if a.ndim != 1 or a.size < 2 or a.shape != b.shape or not np.isfinite([a,b]).all():
            raise ValueError("Invalid display columns")
        if a[0] > a[-1]:
            a, b = a[::-1], b[::-1]
        if not np.all(np.diff(a) > 0) or not a[0] <= x <= a[-1]:
            raise ValueError("Check axis or reference")
        heights.append(float(np.interp(x, a, b)))
    return [x, x], heights
```

Plot as a dashed XY line for matched branches only. Retain actual centers separately. Use bold species labels above area fractions. Sum both branches per state. Keep fixed ratios separate. Reopen and verify worksheets, bindings, verticals, label clearance and vector PDF shading.
