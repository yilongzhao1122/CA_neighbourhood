"""Restore the analysis source layout in a fresh private directory. Never run analyses."""
import argparse
import json
from pathlib import Path
import re

HERE = Path(__file__).resolve().parent
TOKEN = re.compile(r'__CA_([A-Z0-9_]+?)__')
SUFFIXES = {'.py', '.sh', '.cpp', '.inc', '.sql'}
LAYOUT = {'01_catalogue/catalogue_audit': 'local/MAGdb_Database_Profile/scripts',
 '01_catalogue/cds': 'local/cds',
 '01_catalogue/habitat': 'local/habitat',
 '01_catalogue/metadata': 'local/metadata/scripts',
 '01_catalogue/representatives': 'scripts',
 '01_catalogue/rrna': 'local/rrna',
 '01_catalogue/source_counts': 'local/source_counts/scripts',
 '02_screening/anchor_v2': 'model_review_parallel/anchor_v2/code',
 '02_screening/anchor_v3': 'model_review_parallel/anchor_v3/code',
 '02_screening/anchor_v31': 'model_review_parallel/anchor_v3_1_context/code',
 '02_screening/profiles': 'scripts',
 '02_screening/structural_checks': 'local/structural_checks',
 '03_phylogeny/anchor_v31': 'model_review_parallel/anchor_v3_1_context/code',
 '03_phylogeny/diversity': 'local/diversity',
 '03_phylogeny/host_audit': 'local/host_audit',
 '03_phylogeny/host_trees': 'local/host_trees',
 '03_phylogeny/lineages': 'local/CA_Terminology/code',
 '03_phylogeny/mag_v4': 'model_review_parallel/CA_context_v4/bin',
 '03_phylogeny/pc_thresholds': 'local/pc_thresholds',
 '03_phylogeny/richness': 'local/richness',
 '04_neighbourhoods/anchor_v31': 'model_review_parallel/anchor_v3_1_context/code',
 '04_neighbourhoods/historical': 'model_review_parallel/anchor_v3/context/s4_enrichment/methods',
 '04_neighbourhoods/mag_v4': 'model_review_parallel/CA_context_v4/bin',
 '04_neighbourhoods/reference': 'model_review_parallel/CA_context_v4/CA_context_v4/scripts',
 '05_sensitivity/arrangement_checks': 'local/arrangement_checks/code',
 '05_sensitivity/mag_v4': 'model_review_parallel/CA_context_v4/bin',
 '05_sensitivity/manuscript_checks': 'local/manuscript_checks',
 '05_sensitivity/tracing': 'local/manuscript_checks/data',
 '06_isolates/isolate_v4': 'model_review_parallel/CA_context_v4_isolates/bin',
 '06_isolates/paired_regions': 'local/paired_regions',
 '06_isolates/reanalysis': 'local/reanalysis',
 '07_statistics/mag_v4': 'model_review_parallel/CA_context_v4/bin',
 '07_statistics/methods_checks': 'local/methods_checks',
 '07_statistics/table_checks': 'local/table_checks'}


def inventory(selected):
    found = {}
    for section, folder in LAYOUT.items():
        for src in sorted((HERE / section).iterdir()):
            if src.suffix not in SUFFIXES or not src.is_file():
                continue
            key = src.relative_to(HERE).as_posix()
            if selected and not any(key == k or key.startswith(k + '/') for k in selected):
                continue
            dest = Path(folder) / src.name
            if dest in found:
                raise ValueError(f'Duplicate destination {dest}')
            found[dest] = (key, src.read_text(encoding='utf-8'))
    if not found:
        raise ValueError('No matching sources')
    return found


def validate(key, value):
    if not isinstance(value, str) or TOKEN.search(value):
        raise ValueError(key)
    kind = key.split('_')[0]
    if kind in ('PATTERN', 'FAMILY', 'FEATURE'):
        pattern = r'[1-9][0-9]*'
    elif kind == 'SHA256':
        pattern = r'[a-f0-9]{64}'
    elif kind in ('ACCESSION', 'LOCUS', 'MAG'):
        pattern = r'[a-zA-Z0-9][a-zA-Z0-9_.-]*'
    else:
        pattern = r'/[a-zA-Z0-9_./+-]+'
    if not re.fullmatch(pattern, value):
        raise ValueError(f'Invalid or empty value for {key}')
    return value


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--only', action='append', help='Methods-relative file or folder, repeatable')
    mode = ap.add_mutually_exclusive_group(required=True)
    mode.add_argument('--list', action='store_true')
    mode.add_argument('--template', type=Path, help='Write empty JSON fields with source locations')
    mode.add_argument('--out', type=Path, help='New, non-existent work root outside the checkout')
    ap.add_argument('--config', type=Path, help='Private filled template')
    args = ap.parse_args()
    files = inventory(args.only)
    uses = {}
    for dest, (src, code) in files.items():
        if args.list:
            print(f'{src} -> {dest}')
        for i, line in enumerate(code.splitlines(), 1):
            for k in sorted(set(TOKEN.findall(line)) - {'WORK', 'PARENT'}):
                uses.setdefault(k, []).append(f'{src}:{i}')
    if args.list:
        return
    path = (args.template or args.out).resolve()
    if path.is_relative_to(HERE.parent):
        ap.error('Use a private path outside this repository')
    if args.template:
        with path.open('x', encoding='utf-8') as handle:
            json.dump({'values': dict.fromkeys(sorted(uses), ''), 'locations': uses},
                      handle, indent=2)
        return
    if args.config and args.config.resolve().is_relative_to(HERE.parent):
        ap.error('Keep the configuration outside this repository')
    user = json.loads(args.config.read_text(encoding='utf-8'))['values'] if args.config else {}
    values = {k: validate(k, user.get(k, '')) for k in uses}
    values.update(WORK=validate('WORK', str(path)), PARENT=validate('PARENT', str(path.parent)))
    ready = {}
    for dest, (_, code) in files.items():
        code = TOKEN.sub(lambda m: values[m[1]], code)
        if dest.suffix == '.py':
            compile(code, str(dest), 'exec')
        ready[dest] = code
    path.mkdir(parents=True, exist_ok=False)
    for dest, code in ready.items():
        dst = path / dest
        dst.parent.mkdir(parents=True, exist_ok=True)
        with dst.open('x', encoding='utf-8') as handle:
            handle.write(code)
    print(f'Staged {len(ready)} source files. No analyses were run.')


if __name__ == '__main__':
    main()
