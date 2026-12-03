"""Record the min separation of every film solve during one rhs call (diagnostic helper)."""

import mochi.film9.reference as R

LOG = []
_flat, _arc = R.flat_slider_film, R.arc_film_force


def _f(*a, **k):
    out = _flat(*a, **k)
    LOG.append(("flat", out.min_separation_m, out.min_film_thickness_m))
    return out


def _a(*a, **k):
    out = _arc(*a, **k)
    LOG.append(("seat", out.min_separation_m, out.min_film_thickness_m))
    return out


R.flat_slider_film, R.arc_film_force = _f, _a
