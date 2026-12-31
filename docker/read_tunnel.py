"""Read the public Fyllingsdalen tunnel bag and write simple binary files for tunnel_odometry.

usage: read_tunnel.py tunnel.bag <output folder>
Writes scans.bin (points in the IMU frame), imu.csv and radar.csv.
"""
import json
import struct
import sys
from pathlib import Path

import numpy as np
from rosbags.rosbag1 import Reader

ROWS, COLS, PER_PACKET = 128, 512, 16
# Extrinsics from the README of ntnu-arl/lidar_degeneracy_datasets (sensor in the IMU frame)
T_LIDAR, Q_LIDAR = [-0.00171, 0.02149, 0.0358], [0.000462, 0.0008483, 0.0028835, 0.9999954]
T_RADAR, Q_RADAR = [0.07771, 0.02141, -0.03631], [0.953717, 0.0, -0.3007058, 0.0]


def rotation(q):
    x, y, z, w = np.asarray(q) / np.linalg.norm(q)
    return np.array([
        [1 - 2 * (y * y + z * z), 2 * (x * y - z * w), 2 * (x * z + y * w)],
        [2 * (x * y + z * w), 1 - 2 * (x * x + z * z), 2 * (y * z - x * w)],
        [2 * (x * z - y * w), 2 * (y * z + x * w), 1 - 2 * (x * x + y * y)]])


def header(raw):
    sec, nsec, length = struct.unpack_from("<III", raw, 4)
    return sec + 1e-9 * nsec, 16 + length


def ray_table(meta):
    """Direction and offset of every pixel in the Ouster sensor frame (metres)."""
    beam = meta["beam_intrinsics"]
    alt = np.radians(beam["beam_altitude_angles"])[:, None]
    azi = -np.radians(beam["beam_azimuth_angles"])[:, None]
    enc = 2 * np.pi * (1 - np.arange(COLS) / COLS)[None, :]
    n = beam["lidar_origin_to_beam_origin_mm"] * 1e-3
    d = np.stack([np.cos(enc + azi) * np.cos(alt), np.sin(enc + azi) * np.cos(alt),
                  np.sin(alt) * np.ones_like(enc)], -1)
    o = np.stack([n * np.cos(enc), n * np.sin(enc), 0 * enc], -1) - n * d
    m = np.array(meta["lidar_intrinsics"]["lidar_to_sensor_transform"], float).reshape(4, 4)
    return d @ m[:3, :3].T, o @ m[:3, :3].T + m[:3, 3] * 1e-3


def radar_velocity(points, rng):
    """Ego velocity in the radar frame from the Doppler of static points (RANSAC + least squares)."""
    dist = np.linalg.norm(points[:, :3], axis=1)
    keep = dist > 0.3
    a, b = -points[keep, :3] / dist[keep, None], points[keep, 3]
    if len(b) < 5:
        return None
    best = None
    for _ in range(100):
        i = rng.choice(len(b), 3, replace=False)
        if abs(np.linalg.det(a[i])) < 1e-3:
            continue
        ok = np.abs(a @ np.linalg.solve(a[i], b[i]) - b) < 0.15
        if best is None or ok.sum() > best.sum():
            best = ok
    if best is None or best.sum() < 5 or np.linalg.svd(a[best], compute_uv=False)[-1] < 0.3:
        return None
    return np.linalg.lstsq(a[best], b[best], rcond=None)[0], int(best.sum()), len(b)


def main():
    bag, out = Path(sys.argv[1]), Path(sys.argv[2])
    rng = np.random.default_rng(1)
    r_radar, r_lidar = rotation(Q_RADAR), rotation(Q_LIDAR)
    pixel = np.dtype([("range", "<u4"), ("rest", "V12")])
    column = np.dtype([("ts", "<u8"), ("mid", "<u2"), ("status", "<u2"), ("px", pixel, (ROWS,))])
    with Reader(bag) as reader:
        conn = {c.topic: c for c in reader.connections}
        meta = json.loads(next(reader.messages([conn["/os_cloud_node/metadata"]]))[2][4:].decode())
        rays, origins = ray_table(meta)
        rays, origins = rays @ r_lidar.T, origins @ r_lidar.T + T_LIDAR
        trigger = np.array([header(m[2])[0] for m in reader.messages([conn["/sensor_sync_node/trigger_1"]])])
        with open(out / "imu.csv", "w", encoding="utf8") as f:
            for _, _, raw in reader.messages([conn["/vectornav_node/uncomp_imu"]]):
                t, o = header(raw)
                v = np.frombuffer(raw, "<f8", 37, o)
                f.write(",".join(repr(float(x)) for x in [t, *v[13:16], *v[25:28]]) + "\n")
        n_radar = n_ok = 0
        with open(out / "radar.csv", "w", encoding="utf8") as f:
            for _, _, raw in reader.messages([conn["/radar/cloud"]]):
                t, o = header(raw)
                _, width, fields = struct.unpack_from("<III", raw, o)
                o += 12
                for _ in range(fields):
                    o += 4 + struct.unpack_from("<I", raw, o)[0] + 9
                _, step, _, _ = struct.unpack_from("<BIII", raw, o)
                pts = np.frombuffer(raw, "<f4", width * step // 4, o + 13).reshape(width, step // 4)[:, [0, 1, 2, 5]]  # x y z velocity
                vel = radar_velocity(pts.astype(float), rng)
                n_radar += 1
                if vel is not None:
                    n_ok += 1
                    f.write(",".join(repr(float(x)) for x in [t, *(r_radar @ vel[0]), vel[1], vel[2]]) + "\n")
        first = None
        n_scan = 0
        with open(out / "scans.bin", "wb") as f:
            frame, parts = None, []

            def flush():
                pts = np.concatenate(parts)
                f.write(struct.pack("<dI", scan_time, len(pts)))
                f.write(pts.astype("<f4").tobytes())

            for _, _, raw in reader.messages([conn["/os_cloud_node/lidar_packets"]]):
                buf = raw[4:]
                fid = struct.unpack_from("<H", buf, 2)[0]
                cols = np.frombuffer(buf, column, PER_PACKET, 32)
                # The sensor clock restarts its second at every 10 Hz trigger pulse: second = pulse number.
                sec, frac = cols["ts"] // 10**9, (cols["ts"] % 10**9) * 1e-9
                if first is None:
                    first = int(sec[0]) + 1  # the first complete pulse is the first recorded trigger
                t = trigger[0] + 0.1 * (sec.astype(float) - first) + frac
                if fid != frame:
                    if frame is not None and len(parts) == COLS // PER_PACKET:
                        flush()
                        n_scan += 1
                    frame, parts, scan_time = fid, [], float(t[0])
                sel = np.nonzero((cols["status"] & 1) & (cols["mid"] % 2 == 0))[0]
                mid = cols["mid"][sel].astype(int)
                rng_m = (cols["px"]["range"][sel][:, ::2] & 0x7FFFF).T * 1e-3
                xyz = rays[::2][:, mid] * rng_m[..., None] + origins[::2][:, mid]
                dt = np.broadcast_to((t[sel] - scan_time)[None, :], rng_m.shape)
                good = (rng_m > 0.8) & (rng_m < 100)
                parts.append(np.concatenate([xyz[good], dt[good][:, None]], 1))
    print(f"[read] {n_scan} complete scans, {n_ok} of {n_radar} radar velocities, "
          f"trigger steps {np.diff(trigger).min():.4f}..{np.diff(trigger).max():.4f} s")


if __name__ == "__main__":
    main()
