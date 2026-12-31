#!/bin/bash
# The authors' update step in a small stand-in odometry on the public Fyllingsdalen tunnel bag (paper, Exp. 4).
# <data>/tunnel.bag: https://huggingface.co/datasets/ntnu-arl/lidar_degeneracy_datasets (3.5 GB, no login).
# Needs about 1 GB for intermediate files (DRPM_OUT, default: a temporary folder) and 10 minutes.
set -eu
bag=${1:-/data/tunnel.bag}
out=${DRPM_OUT:-$(mktemp -d)}
python3 /demo/read_tunnel.py "$bag" "$out"
for mode in prior plain zhang:123 drpm; do
  tunnel_odometry "$out" "$mode" "$out/tunnel_${mode/:/_}.csv"
done
echo "== the same with s = 30 instead of the paper's 10 (diagnosis) =="
DRPM_SNR=30 tunnel_odometry "$out" drpm "$out/tunnel_drpm_s30.csv"
echo "== evaluation with the paper's parameters =="
python3 /demo/evaluate_tunnel.py "$out"
