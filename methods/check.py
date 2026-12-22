"""Run the original reference tests and compare both conditional likelihood engines."""
from pathlib import Path
import math
import os
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent


def main():
    if not __debug__:
        raise SystemExit('Run without -O so that the upstream assertions are enabled.')
    reference = HERE / '04_neighbourhoods/reference'
    subprocess.run([sys.executable, '-B', reference / 'test_reference.py'], check=True)
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp) / 'src'
        files = ['04_neighbourhoods/reference/reference.py',
                 '07_statistics/mag_v4/common.py', '07_statistics/mag_v4/probability.py',
                 '06_isolates/isolate_v4/core.py', '06_isolates/isolate_v4/likelihood.py']
        subprocess.run([sys.executable, '-B', HERE / 'stage.py', '--out', root,
                        *(arg for f in files for arg in ('--only', f))], check=True)
        mag = root / 'model_review_parallel/CA_context_v4'
        isolates = root / 'model_review_parallel/CA_context_v4_isolates'
        # common.py and core.py read their environment on import.
        env = {**os.environ, **dict.fromkeys('OVWR', str(root)), 'I': str(isolates),
               'N': str(mag), 'B': str(mag)}
        subprocess.run([sys.executable, '-B', __file__, '--worker'], cwd=tmp, env=env, check=True)


def compare():
    sys.path[:0] = [str(Path(os.environ[x]) / 'bin') for x in ('N', 'I')]
    import probability
    import likelihood
    print(probability.qc())
    # m controls and k positives per matched set are encoded as 100*m + k.
    n = 0
    for codes in [(), (101,), (202, 301), (201, 302, 503), (501,) * 10]:
        for obs in range(len(codes) + 1):
            first = probability.likelihood(obs, codes)
            second = likelihood.likelihood(obs, codes)
            assert len(first) == len(second)
            for x, y in zip(first, second):
                assert (math.isnan(x) and math.isnan(y)) or math.isclose(
                    x, y, rel_tol=1e-10, abs_tol=1e-12), (codes, obs, x, y)
            n += 1
    print(f'Both implementations agreed on {n} synthetic cases.')


if __name__ == '__main__':
    if sys.argv[1:] == ['--worker']:
        compare()
    else:
        main()
