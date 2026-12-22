"""Resume-safe ordered metadata work; never activates S2 inputs on its own."""
from pathlib import Path
import json, psutil, subprocess, sys, time, traceback
from novel_stage_runtime import O, now, atomic

D = O / 'source_metadata/spire_native_origin_v1'


def main():
    origin = D / 'SOURCE_ORIGIN_SUMMARY.json'
    handle = json.loads((D / 'RECOVERY_PROCESS.json').read_text())
    while not origin.exists():
        process = psutil.Process(handle['pid'])
        assert process.username() == handle['user'] and abs(process.create_time()-handle['created']) < .01
        assert process.status() != psutil.STATUS_ZOMBIE, 'origin transfer terminated without complete summary'
        time.sleep(10)
    assert json.loads(origin.read_text())['component_complete']
    for program, terminal in [
        ('resolve_spire_origin_registrations.py', D / 'ena_registration/REGISTRATION_SUMMARY.json'),
        ('prepare_extended_registered_study_sources.py', O / 'source_metadata/study_identifiers_v2/SOURCE_METADATA_SUMMARY.json')]:
        if not terminal.exists():
            subprocess.run([sys.executable, str(O / 'scripts' / program)], check=True)
        assert json.loads(terminal.read_text()).get('component_complete',
            json.loads(terminal.read_text()).get('source_metadata_component_complete', False))
    atomic(D / 'ORDERED_EXTENSION_DONE.json', {'completed_utc': now(),
        'source_overlay': str(O / 'source_metadata/study_identifiers_v2/SOURCE_METADATA_SUMMARY.json'),
        'pipeline_inputs_activated': False, 'scientific_QA_or_context_acceptance': False})
    print('SPIRE exact-source overlay complete; original S2 pipeline still requires explicit integration/readback', flush=True)


if __name__ == '__main__':
    try: main()
    except Exception:
        (D / 'ORDERED_EXTENSION_FAILURE.txt').write_text(traceback.format_exc())
        raise
