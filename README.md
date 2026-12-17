# ASL QC Toolbox on public BIDS data

I ran the [ASL QC Toolbox](https://github.com/Jitmisra/osipy-qc) (osipy-qc v1.0) end to end on public ASL data, to see how it does on the kind of data v2.0 is meant for: existing study data, checked by someone who isn't an ASL expert.

The pipeline:
1. Take raw pCASL scans from OpenNeuro [ds000240](https://openneuro.org/datasets/ds000240) ("Resting State Perfusion in Healthy Aging", v2.0.0, CC0), subjects sub-01 to sub-03.
2. Compute CBF maps with [osipy](https://github.com/OSIPI/osipy):
   - split the series into control, label and M0 volumes with `aslcontext.tsv`;
   - take control minus label;
   - correct the M0;
   - apply the single-PLD pCASL model with the values from the JSON sidecar.
3. Grade each CBF map and its raw series with osipy-qc.
4. Write every value that had to be guessed to `decisions.json`, next to the map.

## Results

| | sub-01 | sub-02 | sub-03 |
|---|---|---|---|
| Mean CBF in a rough brain mask (mL/100g/min) | 38.4 | 45.9 | 59.3 |
| osipy-qc verdict | PASS | PASS | PASS |
| Checks decided | 5 of 16 | 5 of 16 | 5 of 16 |

The values are in the usual range for healthy adults. Each subject's `decisions.json` and the HTML report for sub-01 are in [results/](results/).

### Fault test

`make_faults.sh` copies sub-01 twice, injects one realistic error into each copy, and grades both.

| Injected fault | Result |
|---|---|
| Control and label swapped in `aslcontext.tsv` | Caught twice: `3.5.brain_cbf` FAIL (negative CBF) and `5.3.swap` FAIL |
| `PostLabelingDelay` written as 1500 (milliseconds) instead of 1.5 (seconds) | Missed. The CBF map came out all zeros, `3.5.brain_cbf` said UNKNOWN, `5.1.schema` passed, and the overall verdict was PASS |

## What I noticed

1. **M0 stored inside the ASL series isn't used by the M0 checks.** With BIDS `M0Type: "Included"`, `6.2.m0_tr` and `6.5.m0_geometry` stay UNKNOWN, though the answers are in the ASL series and its sidecar. I opened a fix: [osipy-qc#2](https://github.com/Jitmisra/osipy-qc/pull/2). With it, `6.5` passes, and `6.2` points out that this dataset gives the M0 TR as 0.
2. **An all-zero CBF map passes overall.** `3.5.brain_cbf` returns UNKNOWN, and UNKNOWN doesn't count against the verdict. That's right when an input is missing, but here the map exists and is empty.
3. **`5.1.schema` checks that fields are present, not that their values make sense.** A 1500-second post-labeling delay passes. Unit mix-ups like this are common in old study data.
4. **Most checks need grey and white matter maps.** Without them, 11 of 16 checks can't run. For non-expert users, how to get those maps (segmentation plus registration to the ASL grid) is an open design question.
5. **The cohort summary hides coverage.** It reports "3 of 3 PASS" even though each subject had only 5 of 16 checks decided.

### The dataset's sidecar disagrees with its README

| Field | README | `asl.json` |
|---|---|---|
| Scanner | Trio TIM | Prisma |
| Readout | 3D GRASE | `3D_SPRIAL` |
| Echo time | 29 ms | 0.0029 s (2.9 ms) |
| Background suppression | used | `false` |
| The 10 `m0scan` volumes | unsuppressed control/label pairs used as M0 | marked as true M0 |

Any check that trusts the sidecar sees the wrong values. This is the main reason metadata checks matter for retrospective data.

## Limitations

- The brain mask is a simple threshold on M0 (20% of the robust maximum), so it includes some non-brain tissue. osipy-qc's own mask gives a mean of 52 for sub-01.
- T1 of blood, T1 of tissue and the partition coefficient are ASL white-paper defaults for 3T (Alsop et al., 2015), not values from the dataset.
- I haven't compared the maps against a reference pipeline such as ASLPrep or ExploreASL.
- Only single-PLD pCASL with an included M0, on three subjects.

## Running it

Python 3.12. Pinned to the osipy and osipy-qc commits I used:

```
python -m venv .venv && . .venv/bin/activate
pip install -r requirements.txt
```

Download `dataset_description.json` and `sub-01/perf` to `sub-03/perf` from [ds000240](https://openneuro.org/datasets/ds000240) into one folder, for example `ds000240/`. Then:

```
python bids_asl_to_qc.py ds000240 out
osipy-qc out/sub-01
osipy-qc out/sub-01 --html out/sub-01/qc_report.html
sh make_faults.sh ds000240 faults
```

## AI use

I used an AI coding assistant while writing `bids_asl_to_qc.py` and `make_faults.sh`. I read and checked every step, and the results above come from my own runs.
