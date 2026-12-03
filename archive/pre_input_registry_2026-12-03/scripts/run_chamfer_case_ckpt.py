"""Resumable wrapper around scripts/run_chamfer_case.py for shells with a short time limit:
the kit's per-frame steps (vane registration, vane flanks, levelling, groove search, frame fit)
are cached on disk by call order; each call stops after BUDGET s and the next call resumes.
GIF/overlay drawing of the kit is skipped (the comparison GIF is made separately).

    python scripts/run_chamfer_case_ckpt.py <case_dir> <out_root> {c01|wmap} <cache_dir>
Prints DONE when the measurement folder is complete.
"""
from __future__ import annotations
import pickle, sys, time
from pathlib import Path
import numpy as np

T0 = time.time()
BUDGET = 150.0
sys.path.insert(0, str(Path(__file__).resolve().parent))
import run_chamfer_case as RC  # noqa: E402
from bench import field as F  # noqa: E402
from bench.pipeline import edges as E  # noqa: E402

case_dir, out_root, mode, cache = sys.argv[1], sys.argv[2], sys.argv[3], Path(sys.argv[4])
cache.mkdir(parents=True, exist_ok=True)


class Ckpt(Exception):
    pass


def store(name):
    p = cache / f"{name}.pkl"
    return (pickle.loads(p.read_bytes()) if p.exists() else {}), p


def cached(name, fn):
    data, path = store(name)
    state = {"k": 0, "dirty": 0}

    def wrap(*a, **kw):
        k = state["k"]; state["k"] += 1
        if k in data:
            return data[k]
        if time.time() - T0 > BUDGET:
            path.write_bytes(pickle.dumps(data))
            raise Ckpt(f"{name} at {k}")
        r = fn(*a, **kw)
        data[k] = r; state["dirty"] += 1
        if state["dirty"] >= 5:
            path.write_bytes(pickle.dumps(data)); state["dirty"] = 0
        return r

    def flush():
        path.write_bytes(pickle.dumps(data))
    wrap.flush = flush
    return wrap


class LazyLevel(list):
    def __init__(self, images, tilts):
        super().__init__([None] * len(images))
        self.images, self.tilts = images, np.broadcast_to(np.asarray(tilts, float), (len(images),))
        self.mem = {}

    def __getitem__(self, k):
        if isinstance(k, slice):
            return [self[i] for i in range(*k.indices(len(self)))]
        p = cache / f"lev_{k:04d}.npy"
        if p.exists():
            return np.load(p)
        if time.time() - T0 > BUDGET:
            raise Ckpt(f"level at {k}")
        im = E.__dict__["_orig_level"]([self.images[k]], self.tilts[k])[0]
        np.save(p, im)
        return im

    def __iter__(self):
        return (self[k] for k in range(len(self)))


E._orig_level = E.level
E.level = lambda images, tilts: LazyLevel(images, tilts)
wrappers = []
for nm in ("vane_frame", "find_groove", "fit_frame", "fit_groove"):
    w = cached(nm, getattr(E, nm)); setattr(E, nm, w); wrappers.append(w)
vr = cached("vane_registration", F.vane_registration); F.vane_registration = vr; wrappers.append(vr)
F.film_profile_gifs = lambda *a, **k: []
import os


def _dump(out, files, images, r):
    """DUMP_ER=<path>: keep what the overlays need (per-frame cameras, tilts, crank angle, DOF)."""
    path = os.environ.get("DUMP_ER")
    if path:
        Path(path).write_bytes(pickle.dumps(dict(theta=r.theta, dof=r.dof, tilts=r.tilts, cams=r.cams,
                                                 vane=r.vane, files=[str(f) for f in files])))


E.overlay = _dump

try:
    RC.main(case_dir, out_root, mode, rpm=int(os.environ.get("RIG_RPM", "3600")))   # RIG_RPM: 2700 for the 45 Hz records
    print("DONE", flush=True)
except Ckpt as c:
    for w in wrappers:
        w.flush()
    print(f"CHECKPOINT {c} after {time.time() - T0:.0f}s", flush=True)
