#!/bin/bash
# Default demo: authors' example, their reference numbers, and our Monte Carlo checks of the noise model.
# The last line judges only the authors' reference numbers and the noise model (A2, B1-B4, B6-B8).
# B5, C2 and C4 are known to fail; they are printed and explained in the replication log.
set -u
out=$(mktemp -d)
echo "== authors' example =="
/example/build/example || exit 1
echo "== reference numbers in src/data.h =="
test_reference; reference=$?
echo "== Monte Carlo (ours) =="
test_monte_carlo "$out" | tee "$out/mc.txt"
test_normals "$out" | tee -a "$out/mc.txt"
model=$(grep -cE '^\[(B1|B2|B3|B4|B6|B7|B8)\] PASS' "$out/mc.txt")
known=$(grep -oE '^\[[^]]+\] FAIL' "$out/mc.txt" | tr '\n' ' ')
echo "[demo] reference numbers: $([ "$reference" = 0 ] && echo PASS || echo FAIL); noise model checks passed: $model of 7; other failures: ${known:-none}"
if [ "$reference" = 0 ] && [ "$model" = 7 ]; then echo "[demo] RESULT: PASS (reference numbers and noise model)"; else echo "[demo] RESULT: FAIL"; exit 1; fi
