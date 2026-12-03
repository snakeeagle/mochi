"""Dot-grid calibration of the USB microscope (Component_profile/Cali, 2026-11-13).
Finds the dot centres, indexes them on a lattice and fits affine lattice + radial distortion
p_u = c + (p_d - c)(1 + k1 r^2 + k2 r^4) (r in px / 320). Prints pitch [px] per lattice axis,
dot diameter [px], k1, k2, residual RMS."""
import sys, json
import numpy as np, cv2
from scipy.optimize import least_squares
from scipy.spatial import cKDTree
from pathlib import Path

def dots(f):
    g = cv2.imread(str(f), 0).astype(np.float32)
    bg = cv2.GaussianBlur(g, (0, 0), 25)
    n = bg - g
    th = (n > 0.5 * np.percentile(n, 99.5)).astype(np.uint8)
    th = cv2.morphologyEx(th, cv2.MORPH_OPEN, np.ones((3, 3), np.uint8))
    k, lab, st, cen = cv2.connectedComponentsWithStats(th)
    out, D = [], []
    for i in range(1, k):
        x, y, w, h, a = st[i]
        if a < 80 or a > 3000 or x < 3 or y < 3 or x + w > 636 or y + h > 476 or abs(w - h) > 0.3 * max(w, h):
            continue
        m = (lab[y:y+h, x:x+w] == i)
        wgt = n[y:y+h, x:x+w] * m
        yy, xx = np.mgrid[y:y+h, x:x+w]
        out.append([(wgt * xx).sum() / wgt.sum(), (wgt * yy).sum() / wgt.sum()])
        D.append(2 * np.sqrt(a / np.pi))
    return np.array(out), np.array(D)

def fit(p, c0=np.array([319.5, 239.5])):
    t = cKDTree(p); d, i = t.query(p, k=5)
    v = p[i[:, 1:]] - p[:, None, :]
    v = v.reshape(-1, 2); v = v[np.linalg.norm(v, axis=1) < 1.3 * np.median(d[:, 1])]
    ang = np.arctan2(v[:, 1], v[:, 0]) % np.pi
    a1 = np.median(ang[(ang < np.pi / 2)]) if (ang < np.pi/2).sum() > (ang >= np.pi/2).sum() else np.median(ang)
    pitch0 = np.median(d[:, 1])
    e1 = np.array([np.cos(a1), np.sin(a1)]) * pitch0; e2 = np.array([-e1[1], e1[0]])
    o = p[np.argmin(np.linalg.norm(p - c0, axis=1))]
    ij = np.round(np.linalg.solve(np.c_[e1, e2], (p - o).T).T)
    def res(q):
        A = q[:4].reshape(2, 2); tt = q[4:6]; k1, k2 = q[6], q[7]
        r2 = ((p - c0) ** 2).sum(1) / 320 ** 2
        pu = c0 + (p - c0) * (1 + k1 * r2 + k2 * r2 ** 2)[:, None]
        return (pu - (ij @ A.T + tt)).ravel()
    q0 = np.r_[np.c_[e1, e2].ravel(), o, 0, 0]
    s = least_squares(res, q0)
    A = s.x[:4].reshape(2, 2)
    r = res(s.x).reshape(-1, 2)
    return dict(pitch_px=np.linalg.norm(A, axis=0).tolist(), angle_deg=float(np.degrees(np.arccos(abs(A[:,0]@A[:,1])/np.prod(np.linalg.norm(A,axis=0))))),
                k1=float(s.x[6]), k2=float(s.x[7]), rms_px=float(np.sqrt((r ** 2).mean())), n=len(p),
                rms_no_dist=None)

if __name__ == "__main__":
    for f in sys.argv[1:]:
        p, D = dots(f)
        if len(p) < 9:
            print(f, 'dots', len(p)); continue
        r = fit(p)
        print(Path(f).name, 'n', r['n'], 'pitch px', np.round(r['pitch_px'], 3), 'ortho', round(r['angle_deg'], 2),
              'k1', round(r['k1'], 5), 'k2', round(r['k2'], 5), 'rms', round(r['rms_px'], 3), 'D_med px', round(float(np.median(D)), 2))
