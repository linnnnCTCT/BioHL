# MFASS R1 development score replay (post-study recovery)

The 6,540 original DEV rows each have two newly replayed, frozen model scores in [loco_DEV_replay.csv.gz](loco_DEV_replay.csv.gz). These are NOT newly chosen predictions or historical R1-REF H/LOCO outputs. The archived authors originally retained only score digests for DEV; this independent replay exactly matched both digests and both full-precision APs. The historical R1 strict cross-machine failure and original R1-REF metrics remain unchanged.

The file contains four columns: public KosuriLab assay `id`, public source physical `source_line`, score_A26 and score_B30. Neither original sequence strings nor assay truth values are included. The released row order is the original DEV order. The original public source table's complete byte digest and all four historical row membership hashes were verified. Independently reconstructed the original within-split ordering by the registered source-line hash order and anonymous chromosome-block order. Compared all 13,848 FIT and 6,540 DEV rows to the original kit's observed reference/alternative encoding, binary labels, block, and 170 bp natural reference segment in the existing window. Every row agreed; no duplicate public IDs. This check was done locally using legitimately recovered original data and the public pinned source, without forwarding source records.

## Exact replay
```sh
python3 -B reproducibility/mfass/replay_loco_dev.py --source /path/to/snv_data_clean.txt --kit /path/to/authorized-original-R1-kit --output /tmp/replayed_dev.csv
sha256sum /tmp/replayed_dev.csv
```
This script is newly written release verification code. It imports the exact recovered `entry.py` for each frozen winner; no changes to those models or parameters. It checks original kit SHA-256, source membership hashes, row mapping, full AP and float64 score SHA before writing any public data. It uses the documented fixed seed 261100241, forward and reverse direction arithmetic mean, and locked dependencies. If an environment produces a different strict value, the script refuses export; do not adjust the acceptance threshold.

Observed reference-environment check (AMD EPYC 9V74, OpenBLAS SkylakeX, Python 3.12.16, NumPy/SciPy/sklearn and thread count specified in the [main MFASS reproduction report](README.md)):

```text
Verified every source-row mapping (public ID, WT context, observed ref/alt, label and anonymous chromosome block)
A26 n=6540 AP=0.32355945931432056 score_sha256=bdead5c29154d58efd56efed3cab9952a3a82247f3b5be9b5491c9aa9f13c111
B30 n=6540 AP=0.25947184591855077 score_sha256=999f565cb4c49b2f3e84f68c5170cd73c9bc3b87670c875a5e66ff304e8e9c3c
```

Compressed SHA-256: `c95a5c681e8779af374754591f6d1450f7b81807fce6cffee29d8194a9f30e26`.
Uncompressed CSV SHA-256: `f503eb1c1fdfc918c20678fee00e6893fbb4357d9a3de71205acbf4be2397676`.
