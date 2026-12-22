set -euo pipefail
umask 077
N=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
cd "$N"
O=$(cd ../.. && pwd)
V=$O/model_review_parallel/anchor_v3_1_context
W=$O/s2_mags/targeted_taxonomy/analysis_input_r226
R=__CA_REFERENCES__/CA8_FULL_MAG_RESURVEY_20261202
P=__CA_REFERENCES__/CA_activity_PLM_benchmark_20261120/.venv/bin/python
export P N O V W R PYTHONPATH=$R/../CA8_PUBLIC_THRESHOLD_AUDIT_20261206/dependencies PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 TMPDIR=$N/tmp
export LC_ALL=C.UTF-8
