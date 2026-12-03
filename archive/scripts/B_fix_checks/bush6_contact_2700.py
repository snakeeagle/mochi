"""G-T 7 DOF (M1) static (A) and dynamic (B) at 2700 rpm (PC2 45 Hz record), pressure condition PC2.

Same model and settings as scripts/bush6_contact.py (which runs 3600 rpm); only the speed and the
output folder change, so the 3600 rpm results stay as they are:

    PYTHONPATH=src python scripts/bush6_contact_2700.py            # pc2/M1-A, pc2/M1-B
    PYTHONPATH=src python scripts/bush6_contact_2700.py fields     # film thickness fields -> gt7_fields.npz

Output -> results/bush6_contact_2700rpm/pc2/{M1-A,M1-B}/ (+ cache/gas_pc2.npz at 2700 rpm).
"""
from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))

import bush6_contact as B  # noqa: E402

B.RPM = 2700
B.OUT = ROOT / "results" / "bush6_contact_2700rpm"
CASES = ("pc2/M1-A", "pc2/M1-B")


def save_fields() -> None:
    """Film thickness along the four films, every 0.5 deg, for M1-A and M1-B (bush6_compare.gap_field_for)
    -> pc2/gt7_fields.npz, in the kit's film coordinates: curved beta_bush (deg, + mouth), flat s (mm,
    + mouth, wet-centred as the kit: s_kit = s_flat_centre - w, w = half the dry flat length)."""
    import numpy as np

    import bush6_compare as BC  # after the patch: BC.OUT = B.OUT

    model = BC.datum_model("pc2")
    s_c, s_f = BC.common_grids(model)
    th = np.radians(BC.THETA_DEG)
    w = np.array([0.5 * max(model.full_flat - BC.flat_contact_length_m(model.geometry, t, model.bush), 0.0) for t in th])
    out = dict(theta_deg=BC.THETA_DEG, beta_deg=np.degrees(s_c / model.radius), s_flat_centre_mm=s_f * 1e3,
               flat_shift_mm=w * 1e3, rpm=B.RPM)
    for cid in ("M1-A", "M1-B"):
        data = BC.load_case("pc2", cid)
        f = BC.gap_field_for(model, "pc2", cid, data)
        for face in BC.FACES:
            out[f"{cid.replace('-', '_')}__{face}_um"] = f[face] * 1e6
        out[f"{cid.replace('-', '_')}__meta"] = np.array(json_meta(data["meta"]))
    np.savez(B.OUT / "pc2" / "gt7_fields.npz", **out)
    print("fields ->", B.OUT / "pc2" / "gt7_fields.npz")


def json_meta(meta: dict) -> str:
    import json

    return json.dumps({k: meta.get(k) for k in ("case", "rpm", "periodic", "revolutions", "status_counts", "wall_s")}, default=float)


if __name__ == "__main__":
    if sys.argv[1:2] == ["fields"]:
        save_fields()
        raise SystemExit(0)
    B.gas_grid("pc2")
    for name in sys.argv[1:] or CASES:
        print(B.run_case(name), flush=True)
