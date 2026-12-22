set -euo pipefail
export I=__CA_WORK__/model_review_parallel/CA_context_v4_isolates B=__CA_WORK__/model_review_parallel/CA_context_v4
source "$B/bin/env.sh";cd "$I"
export TMPDIR="$I/tmp" PYTHONDONTWRITEBYTECODE=1 PYTHONPATH="$I/bin:$PYTHONPATH"
export TA=__CA_ENVIRONMENTS__/annot-test/bin
export PATH="$TA:$PATH"
