"""Public BIDS ASL -> CBF map with osipy -> graded by osipy-qc.

Takes raw ASL data in the BIDS layout (sub-XX/perf/sub-XX_asl.nii.gz, its .json
sidecar and its _aslcontext.tsv) and, for each subject:

1. splits the 4D series into control, label and m0scan volumes using aslcontext.tsv
2. computes the perfusion-weighted image (delta M = control - label) with osipy
3. builds the M0 (calibration) image from the m0scan volumes, corrected with osipy
4. quantifies CBF (mL/100g/min) with osipy's single-PLD pCASL model, using the
   acquisition parameters from the BIDS sidecar
5. writes an output folder per subject that osipy-qc understands: the CBF map,
   plus the raw series in raw/, so osipy-qc grades both the map (Stream B) and the
   acquisition (Stream A)

Every assumption made along the way (a missing or invalid sidecar value replaced by
a fallback) is recorded in decisions.json next to the CBF map, because a QC tool
for old study data is only as honest as the record of what was guessed.

Usage:
    python bids_asl_to_qc.py <bids_root> <out_dir> [sub-01 sub-02 ...]
"""

from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

import nibabel as nib
import numpy as np

import osipy
from osipy.asl import (
    ASLQuantificationParams,
    LabelingScheme,
    M0CalibrationParams,
    compute_control_label_difference,
)

# Literature defaults (ASL white paper, Alsop et al. MRM 2015) used when the
# sidecar does not state a value. Times in milliseconds, which is what osipy's
# ASL API expects.
T1_BLOOD_MS_3T = 1650.0
T1_TISSUE_MS_3T = 1330.0
PARTITION_COEFFICIENT = 0.9


def read_aslcontext(path: Path) -> list[str]:
    """Return the volume_type column of an aslcontext.tsv, one entry per volume."""
    with path.open() as fh:
        return [row["volume_type"].strip() for row in csv.DictReader(fh, delimiter="\t")]


def brain_mask_from_m0(m0: np.ndarray, fraction: float = 0.2) -> np.ndarray:
    """Crude brain mask: voxels brighter than `fraction` of the robust maximum.

    Good enough to keep background noise out of the CBF statistics. It is NOT a
    grey/white matter segmentation; that needs a tool like FSL FAST or SynthSeg.
    """
    robust_max = np.percentile(m0[m0 > 0], 99)
    return m0 > fraction * robust_max


def process_subject(bids_root: Path, sub: str, out_root: Path) -> dict:
    perf = bids_root / sub / "perf"
    asl_img = nib.load(perf / f"{sub}_asl.nii.gz")
    data = np.asarray(asl_img.dataobj, dtype=np.float64)
    sidecar = json.loads((perf / f"{sub}_asl.json").read_text())
    context = read_aslcontext(perf / f"{sub}_aslcontext.tsv")
    decisions: list[str] = []

    if len(context) != data.shape[-1]:
        raise ValueError(f"{sub}: aslcontext has {len(context)} rows, series has {data.shape[-1]} volumes")
    if sidecar.get("ArterialSpinLabelingType") != "PCASL":
        raise ValueError(f"{sub}: this prototype only handles PCASL, got {sidecar.get('ArterialSpinLabelingType')}")

    # 1-2. delta M from the control/label pairs (osipy drops the m0scan rows itself)
    delta_m = compute_control_label_difference(data, context, method="pairwise")

    # 3. M0 from the volumes the dataset marks as m0scan (M0Type: Included)
    m0_idx = [i for i, t in enumerate(context) if t == "m0scan"]
    if not m0_idx:
        raise ValueError(f"{sub}: no m0scan volumes; this prototype needs an included M0")
    m0_raw = data[..., m0_idx].mean(axis=-1)

    # The M0 volumes' TR. BIDS puts it in RepetitionTimePreparation; this dataset
    # states 0 there, which is not a repetition time, so fall back to the series TR.
    tr_prep = sidecar.get("RepetitionTimePreparation")
    if isinstance(tr_prep, (int, float)) and tr_prep > 0:
        m0_tr_s = float(tr_prep)
    else:
        m0_tr_s = float(sidecar["RepetitionTime"])
        decisions.append(
            f"RepetitionTimePreparation is {tr_prep!r} (not a valid TR); used RepetitionTime "
            f"{m0_tr_s} s as the M0 TR"
        )

    m0_params = M0CalibrationParams(method="voxelwise", t1_tissue=T1_TISSUE_MS_3T, tr_m0=m0_tr_s * 1000.0)
    _, m0_corrected = osipy.apply_m0_calibration(delta_m, m0_raw, m0_params)
    mask = brain_mask_from_m0(m0_corrected)

    # 4. CBF with osipy's single-PLD pCASL model, parameters from the sidecar
    efficiency = sidecar.get("LabelingEfficiency")
    if efficiency is None:
        efficiency = 0.85
        decisions.append("LabelingEfficiency missing; used the white-paper pCASL default 0.85")
    quant = ASLQuantificationParams(
        labeling_scheme=LabelingScheme.PCASL,
        label_duration=float(sidecar["LabelingDuration"]) * 1000.0,
        pld=float(sidecar["PostLabelingDelay"]) * 1000.0,
        labeling_efficiency=float(efficiency),
        t1_blood=T1_BLOOD_MS_3T,
        partition_coefficient=PARTITION_COEFFICIENT,
    )
    decisions.append(
        f"T1 blood {T1_BLOOD_MS_3T} ms, T1 tissue {T1_TISSUE_MS_3T} ms, lambda "
        f"{PARTITION_COEFFICIENT}: white-paper 3T defaults, not stated by the dataset"
    )
    cbf = osipy.quantify_cbf(delta_m=delta_m, m0=m0_corrected, params=quant, mask=mask).cbf_map.values
    cbf = np.where(mask, cbf, 0.0)

    # 5. a folder osipy-qc grades as one subject: CBF map + raw series
    out = out_root / sub
    raw = out / "raw"
    raw.mkdir(parents=True, exist_ok=True)
    nib.save(nib.Nifti1Image(cbf.astype(np.float32), asl_img.affine), out / f"{sub}_cbf.nii.gz")
    for f in perf.iterdir():
        link = raw / f.name
        if not link.exists():
            link.symlink_to(f.resolve())

    summary = {
        "subject": sub,
        "m0_tr_s": m0_tr_s,
        "labeling_efficiency": float(efficiency),
        "pld_s": sidecar["PostLabelingDelay"],
        "labeling_duration_s": sidecar["LabelingDuration"],
        "brain_voxels": int(mask.sum()),
        "cbf_mean_in_brain": round(float(cbf[mask].mean()), 1),
        "cbf_median_in_brain": round(float(np.median(cbf[mask])), 1),
        "negative_fraction": round(float((cbf[mask] < 0).mean()), 3),
        "decisions": decisions,
    }
    (out / "decisions.json").write_text(json.dumps(summary, indent=2))
    return summary


def main() -> None:
    bids_root, out_root = Path(sys.argv[1]), Path(sys.argv[2])
    subjects = sys.argv[3:] or sorted(p.name for p in bids_root.glob("sub-*") if p.is_dir())
    for sub in subjects:
        s = process_subject(bids_root, sub, out_root)
        print(f"{sub}: mean CBF {s['cbf_mean_in_brain']} (median {s['cbf_median_in_brain']}) "
              f"mL/100g/min over {s['brain_voxels']} voxels; {len(s['decisions'])} assumptions")


if __name__ == "__main__":
    main()
