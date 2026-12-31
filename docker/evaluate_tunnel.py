"""Evaluate the runs of tunnel_odometry against the values of the paper's Exp. 4.

usage: evaluate_tunnel.py <folder with tunnel_*.csv>
"""
import sys
from pathlib import Path

import numpy as np

PAPER = 498.0  # m, straight distance start-end of "Ours", measured in Fig. 5 with its 25 m bar


def evaluate(name):
    data = np.genfromtxt(name, delimiter=",", names=True)
    pos = np.stack([data[c] for c in "xyz"], 1)
    end = pos[-1] - pos[0]
    length = np.linalg.norm(end)
    axis = end / length
    along = pos @ axis / length
    part = (along > 0.1) & (along < 0.9) & (data["points"] > 0)
    line = f"{name.stem:24s} start-end {length:7.2f} m ({length - PAPER:+7.2f} m)"
    if not part.any():
        print(line)
        return length, 0.0
    lam = np.stack([data[f"l{i}"] for i in range(6)], 1)[part]
    prob = np.stack([data[f"p{i}"] for i in range(6)], 1)[part]
    trans = np.stack([[data[f"ut{i}{c}"] for c in "xyz"] for i in range(6)]).transpose(2, 0, 1)[part]
    low = prob < 0.5
    k = np.argmin(prob, 1)
    u = trans[np.arange(len(k)), k]
    norm = np.linalg.norm(u, axis=1)
    angle = np.degrees(np.arccos(np.clip(np.abs(u @ axis) / np.maximum(norm, 1e-12), 0, 1)))
    good = (low.sum(1) == 1) & (norm >= 0.9) & (angle <= 10)
    counts = np.bincount(low.sum(1), minlength=7) / len(low)
    print(f"{line}  scans {part.sum()}  tunnel axis alone flagged {100 * good.mean():5.1f} %  "
          f"directions flagged 0/1/2+: {100 * counts[0]:.1f}/{100 * counts[1]:.1f}/{100 * counts[2:].sum():.1f} %  "
          f"median lambda_1 {np.median(lam[:, 0]):.1f} lambda_2 {np.median(lam[:, 1]):.1f}  "
          f"median p_1 {np.median(prob[:, 0]):.3g}  points {np.median(data['points'][part]):.0f}")
    return length, good.mean()


def main():
    files = sorted(Path(sys.argv[1]).glob("tunnel_*.csv"))
    result = {f.stem[7:]: evaluate(f) for f in files}
    length, found = result["drpm"]
    d1 = abs(length / PAPER - 1) <= 0.05
    d2 = found >= 0.9
    print(f"[D1] {'PASS' if d1 else 'FAIL'}: DRPM start-end {length:.2f} m, paper {PAPER:.0f} m, limit 5 %")
    print(f"[D2] {'PASS' if d2 else 'FAIL'}: only the tunnel axis is flagged in {100 * found:.1f} % of the tunnel scans, limit 90 %")
    print(f"[demo] RESULT: {'PASS' if d1 and d2 else 'FAIL'} (stand-in odometry)")
    return 0 if d1 and d2 else 1


if __name__ == "__main__":
    sys.exit(main())
