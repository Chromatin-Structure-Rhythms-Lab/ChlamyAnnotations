# Particle lists realigned to the current EMPIAR-11830 tomograms

In February 2025, EMPIAR-11830 replaced its cryo-CARE bin-4 tomograms numbered 1–712, reconstructed with updated
tilt-series alignments. The particle lists below were made on the earlier (superseded) versions of these tomograms. On
the current versions, the particles on many of these tomograms are no longer at the listed positions (see issue
[#24](https://github.com/Chromatin-Structure-Rhythms-Lab/ChlamyAnnotations/issues/24)). The files in this folder are
the same lists, mapped to the current tomograms.

| original | realigned | rows | rows mapped | tomograms mapped |
| -------- | --------- | ---- | ----------- | ---------------- |
| [atpase.star](../star/atpase.star) | [atpase.star](atpase.star) | 933 | 933 | 1 |
| [hsp60.star](../star/hsp60.star) | [hsp60.star](hsp60.star) | 27 | 27 | 1 |
| [mitoribosome.star](../star/mitoribosome.star) | [mitoribosome.star](mitoribosome.star) | 228 | 71 | 11 |
| [putative_prohibitin.star](../star/putative_prohibitin.star) | [putative_prohibitin.star](putative_prohibitin.star) | 279 | 279 | 33 |
| [respirasome.star](../star/respirasome.star) | [respirasome.star](respirasome.star) | 14,393 | 7,707 | 50 |

## How the lists were mapped

For each replaced tomogram with particles, the superseded volume was registered to the current one (both bin 4, 7.84 Å
per voxel). The registration cut 64³-voxel blocks of the superseded volume on a grid and found each block in the current
volume by phase correlation. A rigid transform (rotation and translation) was then fitted to the block positions, and
the particles were mapped with it:

```
X_current = R · X_superseded + t     (rlnCoordinateX/Y/Z, unbinned pixels of 1.96 Å)
A_current = R · A_superseded         (A: RELION rotation matrix of rlnAngleRot, rlnAngleTilt, rlnAnglePsi)
```

- A row is mapped only if its tomogram changed, i.e. if the transform moves some point of the volume by more than
  0.25 bin-4 voxel. That is the case for 87 of the 249 replaced tomograms with particles in this repository. The
  transforms move the volume by up to 85 bin-4 voxels and rotate it by up to 3°.
- All other rows, all other columns and the headers are copied unchanged.
- [transforms_rigid.tsv](transforms_rigid.tsv) lists, for each replaced tomogram with particles:
  - `R00`–`R22` and `tx`, `ty`, `tz` (unbinned pixels);
  - `volume_changed`;
  - the largest shift (`max_displacement_bin4`) and the rotation angle;
  - the median residual of the block positions (bin-4 voxels).
- A few mapped positions lie just outside the 1024 × 1024 × 512 volume: respirasome.star (47 rows; 44 in the original). They are kept.

## Validation and limits

The mapped particles were checked with oriented per-tomogram averages (48-voxel box at bin 4). Averaged at the mapped
positions in the current tomograms, they look like the averages of the original particles in the superseded
tomograms. They were **not** checked by high-resolution subtomogram averaging.

- Per-tomogram averages for every list and replaced tomogram (superseded, current, current with mapped particles):
  https://uermel.github.io/chlamy_position/all_sets.html
- Six example tomograms with sections: https://uermel.github.io/chlamy_position/
- Code, a non-rigid variant of the lists, and a script that applies `transforms_rigid.tsv` to other STAR files:
  https://github.com/uermel/chlamy_position
