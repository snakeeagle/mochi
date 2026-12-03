"""Film thickness along the four films (every 0.5 deg) of existing bush6 results, for the rig GIFs.

    PYTHONPATH=src python scripts/bush6_fields.py seer_a            # 3600 rpm, results/bush6_contact
    PYTHONPATH=src python scripts/bush6_fields.py pc2 2700          # results/bush6_contact_2700rpm

Writes <out>/<key>/gt7_fields.npz with M1_A, M1_B (G-T 7 static, dynamic) and, when the 9-DOF
reference exists, film9 (유막 9 자유도), in the kit's film coordinates (as bush6_contact_2700.fields):
curved beta_bush (deg, + chamber); flat s_kit = s_flat_centre - w_dry/2 (mm).
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))
import bush6_contact as B  # noqa: E402


def main(key: str, rpm: int) -> None:
    B.RPM = rpm
    if rpm != 3600:
        B.OUT = ROOT / "results" / f"bush6_contact_{rpm}rpm"
    import bush6_compare as BC  # after the patch: BC.OUT = B.OUT

    model = BC.datum_model(key)
    s_c, s_f = BC.common_grids(model)
    th = np.radians(BC.THETA_DEG)
    w = np.array([0.5 * max(model.full_flat - BC.flat_contact_length_m(model.geometry, t, model.bush), 0.0) for t in th])
    out = dict(theta_deg=BC.THETA_DEG, beta_deg=np.degrees(s_c / model.radius), s_flat_centre_mm=s_f * 1e3,
               flat_shift_mm=w * 1e3, rpm=rpm, key=key)
    cases = {"M1_A": "M1-A", "M1_B": "M1-B"}
    if (B.OUT / key / "9dof" / "reference.npz").exists():
        cases["film9"] = "9dof"
    for tag, cid in cases.items():
        data = BC.load_9dof(key, model) if cid == "9dof" else BC.load_case(key, cid)
        f = BC.gap_field_for(model, key, cid, data)
        for face in BC.FACES:
            out[f"{tag}__{face}_um"] = f[face] * 1e6
        meta = data["meta"]
        out[f"{tag}__meta"] = np.array(json.dumps({k: meta.get(k) for k in ("case", "rpm", "periodic", "revolutions", "status_counts")}, default=float))
    path = B.OUT / key / "gt7_fields.npz"
    np.savez(path, **out)
    print("fields ->", path, list(cases))


if __name__ == "__main__":
    main(sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 3600)
