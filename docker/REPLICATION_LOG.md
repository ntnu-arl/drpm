---
venue: RAL
year: 2024
repo: ntnu-arl__drpm
url: https://github.com/ntnu-arl/drpm
commit: b39a540
paper: Probabilistic Degeneracy Detection for Point-to-Plane Error Minimization
languages: C++
ros: none
upstream_docker: Dockerfile works
replication_files: "docker/ (Dockerfile.demo, run_demo.sh, test_reference.cpp, test_monte_carlo.cpp, test_normals.cpp, common.h, read_tunnel.py, tunnel_odometry.cpp, evaluate_tunnel.py, run_tunnel.sh, suggested_fix.patch)"
base_image: ubuntu:20.04
gpu_required: "no"
data: "bundled (120 points with reference outputs) and downloaded (public Fyllingsdalen tunnel.bag of the paper's Exp. 4, 3.5 GB, Hugging Face, no login)"
demo: "authors' example, their 84 reference numbers, Monte Carlo checks of the noise model (ours); optional script with the authors' update step in a stand-in odometry on the tunnel bag"
run_command: "docker build -t drpm . && docker build -f docker/Dockerfile.demo -t drpm:demo docker && docker run --rm --cpus=2 drpm:demo"
result: partial
result_detail: "Upstream example runs unchanged and all 84 bundled reference numbers are reproduced; our Monte Carlo confirms the noise mean, variance and p (7 of 7 checks), but the normal covariance of eq. (35) has its two in-plane axes exchanged and can hide a degeneracy; on the public tunnel bag of Exp. 4 our stand-in odometry with the paper's parameters gave 95 m instead of about 500 m (FAIL), 496 m with s=30; the paper's odometry system and the data of Exp. 1-3 are not public, so Tables I-II were not reproduced"
fixes: "none in the authors' code; own tests; own reader for the Ouster packets, IMU and radar of the bag; own stand-in odometry (gyro + radar prior, scan-to-map ICP)"
image_size: 2.21 GB
build_minutes: 2
work_minutes: 55
date: "2026-12-31"
---

## Summary

The repository is one header (`src/degeneracy.h`), an example and bundled data. The authors' Dockerfile builds and runs without changes. `src/data.h` also holds reference outputs that the example never compares; the header reproduces all 84 of them.

The paper has no simulation. We wrote a Monte Carlo test from its equations. The mean and variance of the noise on the Hessian, the Gaussian assumption and the probability p all agree with the header. Three of our checks failed, and they stay failed:

- **Covariance of the normals (C2, C4).** `EstimateNormal` returns the covariance of the normal itself, but eq. (35) and `ComputeNoiseEstimate` use it as the covariance of the rotation η. The two in-plane axes are therefore exchanged. For square patches this hardly matters. For 4:1 patches each axis is wrong by a factor of about 15, and a fully degenerate tunnel axis was missed in 200 of 200 trials.
- **Ground plane 3 m below the sensor (B5).** The spurious yaw information is as large as the true height information, the eigenvectors mix, and height is flagged too in about half of the trials.

For the real data, only the tunnel bag of experiment 4 is public. The paper's odometry system is not. We put the authors' update step into a small odometry of our own. With the paper's parameters it lost the tunnel (95 m instead of about 500 m). With s = 30 instead of 10 it gave 496 m and flagged exactly the tunnel axis in 100 % of the tunnel scans.

Result: **partial**. The code is correct against its own reference and its noise model holds, but no table or figure of the paper was reproduced.

## Repository

- `src/degeneracy.h`: noise estimate (eqs. 13-19), probability (eq. 20), update (eq. 24), normals and their covariance (eqs. 30-35).
- `src/example.cpp`, `src/data.h`: 120 points and normals, weights, sigma_p = 0.10 m, sigma_n = 0.05 rad, reference outputs for U = identity.
- One commit, one branch. Issue 5: the authors have not released the SLAM system used in the paper ("in the works"). Their later public system, ntnu-arl/mimosa, does not contain DRPM (it uses fixed thresholds on a localizability measure).

### What can be tested

| Claim of the paper | Testable here? |
| --- | --- |
| Noise mean and variance of the Hessian, eqs. (15)-(17) | yes, Monte Carlo (ours) and the authors' reference numbers |
| p, eq. (20), and the effect of s | yes, Monte Carlo (ours) |
| Updates in degenerate directions vanish, others stay, eq. (24) | yes, Monte Carlo (ours) |
| Bias of the plain solution, eq. (11). The paper claims no unbiased update | yes, Monte Carlo (ours) |
| Covariance of normals, eqs. (34)-(35) | yes, Monte Carlo (ours) |
| Fixed eigenvalue thresholds do not generalise | in simulation (ours) |
| Exp. 1 and 2 (ANYmal, Tables I and II) | no: data not public |
| Exp. 3 (RelyOn tank) | no: the dataset README still says "will be released", its link is empty |
| Exp. 4 (bicycle tunnel) | data public, odometry not: stand-in only |
| Runtime (17 ms, 5.4 % for the detection) | stand-in only |

## Steps

The limits were written before the first run of each part and were not changed afterwards.

1. Built the authors' image (86 s, load about 5.5) and ran the example: `0.000539823 1 1 0.9985 0.999998 1`.
2. **A, authors' reference data.** `test_reference` compares variances, probabilities, noise mean and Hessian with `src/data.h`.
3. **B and C, our Monte Carlo.** Four scenes (room, tunnel, ground plane, cylinder with floor), 1000 points, sigma_p = 1 cm, sigma_n = 0.05 rad, 20000 trials. The simulation samples noisy points and normals and forms the Hessian with cross products; it does not use the matrix B of eq. (13).
4. B5 and C2 failed. Two follow-up tests, B5b and C4, were written with their predictions before running; both predictions were right.
5. **D, tunnel bag.** Downloaded `tunnel.bag` (3 472 651 034 bytes; SHA-256 equal to the one Hugging Face lists; one broken connection, resumed). `read_tunnel.py` decodes the Ouster packets, the IMU and the radar; the times come from the trigger topic.
6. `tunnel_odometry.cpp` (ours): prior from gyro and radar velocity, five nearest map points per scan point, normals from `EstimateNormal`, LOAM's plane test and weight, up to 10 iterations, update from `SolveWithSnrProbabilities`. Parameters of the paper: sigma_p = sigma_i = 1.5 cm, s = 10, sigma_n_max = 0.10.
7. Our reader first took the radar intensity for the Doppler velocity (wrong field; 920 of 3242 velocities). Corrected before any odometry run (3041 of 3242).
8. Configuration 1 (raw map points at least 0.25 m apart) failed. Configuration 2 (centroids of 0.4 m voxels, LOAM's surface setting) was announced as a single second attempt with the same limits. It failed too.
9. Diagnosis runs with other values of s and sigma_i, without a verdict.

## Result

### A. Authors' reference numbers

```
[A2] 84 of 84 numbers agree; largest error / limit 0.000; largest |dp| 4.53e-13: PASS
```

### B, C. Monte Carlo (ours, not an experiment of the paper)

| Check | Limit | Observed | |
| --- | --- | --- | --- |
| B1 noise mean, 24 directions | 2 % or 4 standard errors | all within 4 standard errors | PASS |
| B2 noise variance, 24 directions | 5 % | largest error 2.2 % | PASS |
| B3 Gaussian noise | cdf difference 0.05 | largest 0.014 | PASS |
| B4 where p crosses 0.5, as a_u/(s mu_u) | 10 % | 1.007, Monte Carlo 1.009 (largest difference of p to the frequency 0.102) | PASS |
| B5 wrong number of degenerate directions, 28800 trials | 1 % missed, 1 % false alarms | 0 % missed, 4.58 % false alarms | **FAIL** |
| B5-fixed: one fixed threshold on the same trials | (paper's claim) | 23.1 % missed, 47.9 % false alarms | claim supported |
| B6 p never increases with s | every trial | 26000 trials | PASS |
| B7 update along the null direction / error elsewhere | 1 % / 5 % of plain least squares | 4e-18 m against 0.050 m / 0.00301 against 0.00301 | PASS |
| B8 bias predicted by eq. (11) | 5 % | 1.9 % | PASS |
| C1 total covariance of the normal | 15 % | 0.998 (1:1 patch), 0.966 (4:1 patch) | PASS |
| C2 per axis, used as cov(η), eq. (35) | 15 % | 4:1 patch: 0.065 and 14.9 times the true value | **FAIL** |
| C3 per axis, read as the covariance of the normal | 15 % | 0.96 to 1.01 | PASS |
| C4 tunnel with 4:1 patches, long side across the axis: degeneracy found | 99 % | 0 of 200 as returned, 200 of 200 with the axes exchanged | **FAIL** |

- With noisy inputs, as in real use, the estimated mean is right (+0.2 to +0.3 % in the null directions) and the variance in a null direction is about 3 times too large. This follows from putting the noisy v̂ into eq. (19), as the paper does.
- **B5.** All 1320 errors are at scale 3: 1311 on the ground plane 3 m below the sensor (of 2400 trials) and 9 in the cylinder. Tested directly (B5b): p of the fixed yaw and height directions is right in 1000 of 1000 trials, while the count over the eigenvectors is wrong in 569.
- **C2.** With n̂ = n + [n]×η (eq. 8), a rotation about one in-plane axis tilts the normal along the other. Eq. (34) derives the covariance of that rotation vector but calls it the covariance of n̂, and eq. (35) then turns it by 90° once more. The code follows eq. (35), so this is in the paper and in the code. Issue 7 begins with the order of the eigenvalues, where the code is right. Its second comment sees this point: eq. (34) has diag(1/λ2, 1/λ1, 0) and the code has 1/mid and 1/max on the matching axes. The user then settled it with a numerical test that used diag(1/λ1, 1/λ2, 0), which is not eq. (34). A one-line correction is to return `S * covariance_of_normal * S.transpose()` with `S = VectorToSkew(normal)`. Isotropic covariances, as in the example, are not affected.

### D. Tunnel bag of experiment 4, stand-in odometry (ours)

Straight distance from start to end. The paper gives "~500 m" in the text; measured in Fig. 5 with its 25 m bar: Ours 498 m, Zhang et al. 385 m.

| Update | Paper (Fig. 5) | Configuration 1 | Configuration 2 |
| --- | --- | --- | --- |
| Prior alone (gyro + radar) | - | 496.96 m | same |
| DRPM, paper's parameters | 498 m | **125.97 m** | **95.38 m** |
| No degeneracy handling | - | 131.43 m | 94.25 m |
| Fixed threshold 123 (Zhang) | 385 m | 496.16 m | 496.21 m |
| DRPM, axes of the normal covariance exchanged | - | 137.24 m | 92.98 m |
| DRPM, s = 30 (diagnosis) | - | 496.16 m | 496.20 m |
| DRPM, s = 100 (diagnosis) | - | not run | 496.04 m |
| DRPM, sigma_i = 3 cm, s = 10 (diagnosis) | - | not run | 496.09 m |

- D1 (within 5 % of 498 m): **FAIL** in both configurations. D2 (only the tunnel axis flagged in 90 % of the tunnel scans): **FAIL**, 0 % and 1.1 %. A repeat of configuration 2 was identical in every pose; the final image gives the same distances for configuration 2 (for configuration 1 see the test of this branch).
- The prior alone is already right to 1 m. The runs near 496 m show that the update did not spoil the prior, not that the lidar measured the length.
- D3: the paper's ranking (DRPM better than the fixed threshold) was not reproduced. The eigenvalues depend on the number of points in our pipeline, so this does not test the paper's threshold.
- Why it failed here: along the correct trajectory of the run with the fixed threshold, the information along the tunnel axis is 9.2 times the predicted noise (median; the limit is s + 1 = 11), and p is below 0.5 in 95.3 % of the tunnel scans. So the detection works there, but barely. The normals have about 0.11 rad of apparent noise along the axis, against 0.036 rad predicted from 1.5 cm.
- At the entrance of the tunnel p falls slowly from 1 to about 0.5 (30 to 40 m from the start). In that stretch the DRPM run falls behind the prior (35.7 m instead of 40.6 m at scan 400), p rises again and stays near 1. Does it matter that p is applied in each of up to 10 iterations, which weakens the damping for middle values of p? Not tested.
- With s = 30, or with sigma_i = 3 cm, exactly the tunnel axis was flagged in 100 % of the tunnel scans.
- Time (2 CPUs, host load 4 to 6): 51 ms per scan for DRPM in configuration 2, with 11.6 % for the detection; 14 ms when the map stays consistent. The paper reports 17 ms and 5.4 % on another CPU and program.

## How to reproduce

```
git clone -b osrr-replication https://github.com/OpenSourceRoboticsRepos/ntnu-arl__drpm.git
cd ntnu-arl__drpm
docker build -t drpm .
docker build -f docker/Dockerfile.demo -t drpm:demo docker
docker run --rm --cpus=2 --memory=24g drpm:demo
```

Tunnel bag (3.5 GB, about 10 minutes, ends with `RESULT: FAIL` for the paper's parameters):

```
curl -L -C - -o <data>/tunnel.bag https://huggingface.co/datasets/ntnu-arl/lidar_degeneracy_datasets/resolve/main/tunnel.bag
docker run --rm --cpus=2 --memory=24g -v <data>:/data drpm:demo /demo/run_tunnel.sh
```

Add `-e NVIDIA_VISIBLE_DEVICES=void` on hosts whose default Docker runtime is nvidia. `DRPM_MAP=thin` selects configuration 1; `DRPM_SNR` and `DRPM_SIGMA_I` change s and sigma_i.

## Limitations / notes

- `[demo] RESULT: PASS` of the default run covers the reference numbers and the noise model only. The line above it lists the failed checks B5, C2 and C4.
- The stand-in odometry has no smoother, no feature selection and no ground-plane prior; the paper's has. Its failure with s = 10 is a finding about this stand-in, not evidence against the paper's result.
- Hinduja and Lee were not implemented. The fixed threshold in B5 was tuned at one reference configuration, not rescaled with the number of points or the weights.
- The run uses every second row and column of the lidar image.
- Small points in the header: it needs `<vector>`, `<iostream>` and `<tuple>` included before it and has no include guard; `EstimateNormal` cannot deduce `N`, and with `float` it does not compile (`std::max(float, double)`).
- Builds used one or two jobs, runs `--cpus=2 --memory=24g`, CPU only.

## Reviewer note (2026-12-31)

The covariance finding was derived again from eqs. (8), (34) and (35) and checked with a separate simulation (0.8 m x 0.2 m patch, 20 points,
40000 trials): variance of the normal 1.01e-4 and 1.74e-3 along the two axes, returned covariance 1.01e-4 and 1.70e-3, but 1.70e-3 and 1.01e-4
when it is used as the covariance of η. So eq. (34) is right as the covariance of the rotation, and eq. (35) exchanges the axes. The B5
rates, the C4 counts, the B5b counts and the start-end distances of the tunnel runs were computed again from the raw files and agree.
`partial` is right: no table or figure of the paper could be repeated.

## Test of this branch

Tested on 2026-12-31, on the computer of the replication (`--cpus=3 --memory=24g`, CPU only, builds with the host network).

- **Build.** Both images were built from the files of this branch on top of b39a540, with the authors' `Dockerfile` and `.dockerignore` unchanged (`.dockerignore` excludes only `build`): 2 minutes in total. The demo took 35 s. Its output is identical to the one of the replication: 84 of 84 reference numbers, 7 of 7 checks of the noise model, and the same three failures (B5, C2, C4).
- **Eqs. (34) and (35), derived and simulated again** with a separate program that does not use the header (0.8 m x 0.2 m patch in a random orientation, 20 points, 60000 trials). Variances along the long and the short side of the patch:

  | | long side | short side |
  | --- | --- | --- |
  | rotation η, simulated | 3.16e-3 | 1.36e-4 |
  | normal n̂, simulated | 1.36e-4 | 3.16e-3 |
  | eq. (34) | 2.98e-3 | 1.34e-4 |
  | eq. (35), and `EstimateNormal` | 1.34e-4 | 2.98e-3 |

  The order of the eigenvalues, the sign of η and the side of the perturbation do not explain the difference. `EstimateNormal` is right as the covariance of the normal; the conversion to η, which `ComputeNoiseEstimate` needs, is missing.
- **`docker/suggested_fix.patch`**, applied in a separate copy: C2 and C4 pass (200 of 200 in both cases). C3 now fails, as it must, because the function no longer returns the covariance of the normal. All other results are the same.
- **Tunnel bag.** `run_tunnel.sh` took 6 minutes and gave the distances of configuration 2 again: prior 496.96 m, no handling 94.25 m, fixed threshold 496.21 m, DRPM 95.38 m (D1 and D2: FAIL), s = 30 496.20 m. With the patch, DRPM gave 92.98 m, so the change does not repair our odometry.
- **Configuration 1 does not repeat exactly.** The final program gave 131.13 m (DRPM), 121.21 m (axes exchanged) and 126.30 m (no handling), instead of 125.97, 137.24 and 131.43 m in the first runs, which used an earlier version of the program. Once the tunnel is lost, the result depends on small details, so differences of this size between the methods have no meaning. The verdict (FAIL) is the same.
