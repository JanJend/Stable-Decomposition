"""Compare small 1%-pruning cases across compiled policies; never runs large crops."""
import argparse
import csv
import datetime
import hashlib
import json
import os
from pathlib import Path
import re
import signal
import statistics
import subprocess
import sys
import time

from . import DATA, HERE, ROOT
from .paper_benchmarks import relation_reducer_policy


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--reference', type=Path, help='Optional frozen previous standard executable')
    parser.add_argument('--isomorphism-checker', type=Path, default=ROOT.parent / 'Persistence-Algebra/build/iso_test')
    args = parser.parse_args()
    executables = dict(standard=ROOT / 'build/paper-immune-runtime/lopper',
                       large=ROOT / 'build/large-dataset-runtime/lopper')
    if args.reference:
        executables['previous_standard'] = args.reference.resolve()
    assert relation_reducer_policy(executables['standard']) == 'cached'
    assert relation_reducer_policy(executables['large']) == 'streamed/bounded'
    stamp = datetime.datetime.now(datetime.timezone.utc).strftime('%Y%m%dT%H%M%SZ')
    output = HERE / 'results' / f'large_dataset_mode_check_{stamp}'
    output.mkdir(parents=True)
    observations = []
    for points in (20, 80, 320, 640):
        source = DATA / f'presentations/immuno/HarvardCRC1_097_CD45_crop_{points}_H1.scc'
        expected = None
        reference_result = None
        for repeat in range(3):
            labels = list(executables)
            labels = labels[repeat:] + labels[:repeat]
            for label in labels:
                stem = f'{points}-{label}-{repeat}'
                result, log, timing = (output / (stem + suffix) for suffix in ('.scc', '.log', '.time'))
                command = [str(executables[label]), str(source), '--epsilon-percent', '1',
                           '--threads', '12', '--profile', '--memory-limit-mb', '20480', '-o', str(result)]
                with log.open('w') as stdout, timing.open('w') as stderr:
                    process = subprocess.Popen(command, stdout=stdout, stderr=stderr, start_new_session=True)
                    try:
                        deadline = time.monotonic() + 120
                        while True:
                            pid, status, usage = os.wait4(process.pid, os.WNOHANG)
                            if pid:
                                code = process.returncode = os.waitstatus_to_exitcode(status)
                                break
                            if time.monotonic() >= deadline:
                                raise TimeoutError(f'Small-case check timed out: {command}')
                            time.sleep(.01)
                    finally:
                        if process.poll() is None:
                            os.killpg(process.pid, signal.SIGKILL)
                            process.wait()
                assert code == 0, (command, log, timing)
                checksum = hashlib.sha256(result.read_bytes()).hexdigest()
                if expected is None:
                    expected = checksum
                    reference_result = result
                equivalence = 'byte-identical'
                if checksum != expected:
                    # Parallel grouping and K's time heuristic can change a presentation basis.
                    check = subprocess.run([str(args.isomorphism_checker), str(reference_result), str(result)],
                                           capture_output=True, text=True, timeout=30)
                    (output / (stem + '.isomorphism.log')).write_text(check.stdout + check.stderr)
                    assert check.returncode == 1 and ' are isomorphic.' in check.stdout, (stem, check.stdout, check.stderr)
                    equivalence = 'exact-isomorphism'
                total = float(re.search(r'^Total\s+1\s+([0-9.]+)\s*$', log.read_text(), re.MULTILINE)[1])
                rss = usage.ru_maxrss * (1 if sys.platform == 'darwin' else 1024)
                timing.write_text(json.dumps(dict(peak_rss_bytes=rss, user_seconds=usage.ru_utime,
                                                  system_seconds=usage.ru_stime)) + '\n')
                observations.append(dict(points=points, mode=label, repeat=repeat, pruning_seconds=total,
                                         peak_rss_bytes=rss, output_sha256=checksum, equivalence=equivalence))
    (output / 'observations.json').write_text(json.dumps(observations, indent=2) + '\n')
    summary = []
    for points in (20, 80, 320, 640):
        for label in executables:
            rows = [r for r in observations if r['points'] == points and r['mode'] == label]
            summary.append(dict(points=points, mode=label,
                median_pruning_seconds=statistics.median(r['pruning_seconds'] for r in rows),
                max_peak_rss_MiB=max(r['peak_rss_bytes'] for r in rows) / 2**20))
    with (output / 'summary.csv').open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(summary[0]))
        writer.writeheader(); writer.writerows(summary)
    (output / 'executables.json').write_text(json.dumps({k: dict(path=str(v),
        sha256=hashlib.sha256(v.read_bytes()).hexdigest()) for k, v in executables.items()}, indent=2) + '\n')
    print(f'PASS: isomorphic pruned modules in all {len(observations)} runs; {output}')
    for row in summary:
        print(row)


if __name__ == '__main__':
    main()
