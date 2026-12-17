#!/bin/sh
# Builds two deliberately broken copies of one subject, runs them through the
# pipeline, and grades them, to see which faults osipy-qc catches.
#   sub-swap : control and label swapped in aslcontext.tsv
#   sub-pldms: PostLabelingDelay written in milliseconds (1500) instead of seconds
# Usage: sh make_faults.sh <bids_root> <work_dir> [sub-01]
set -e
BIDS=$1
F=$2
SUB=${3:-sub-01}
HERE=$(dirname "$0")
SRC=$BIDS/$SUB/perf
rm -rf "$F" && mkdir -p "$F/bids"
cp "$BIDS/dataset_description.json" "$F/bids/"
for case in swap pldms; do
  mkdir -p "$F/bids/sub-$case/perf"
  for x in asl.nii.gz asl.json aslcontext.tsv; do
    cp "$SRC/${SUB}_$x" "$F/bids/sub-$case/perf/sub-${case}_$x"
  done
done
awk 'BEGIN{OFS="\t"} $1=="control"{$1="label"; print; next} $1=="label"{$1="control"; print; next} {print}' \
  "$SRC/${SUB}_aslcontext.tsv" > "$F/bids/sub-swap/perf/sub-swap_aslcontext.tsv"
python -c "import json,sys; p=sys.argv[1]; d=json.load(open(p)); d['PostLabelingDelay']=1500; json.dump(d,open(p,'w'),indent=1)" \
  "$F/bids/sub-pldms/perf/sub-pldms_asl.json"
python "$HERE/bids_asl_to_qc.py" "$F/bids" "$F/out"
for case in swap pldms; do
  echo "##### sub-$case"
  osipy-qc "$F/out/sub-$case" | grep -E "OVERALL|3.5.brain_cbf|5.1.schema|5.3.swap|coverage"
done
