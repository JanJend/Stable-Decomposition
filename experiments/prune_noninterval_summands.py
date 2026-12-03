#!/usr/bin/env python3
"""Two phases per input: prune all non-interval blocks, then decompose every result."""
import argparse
from collections import Counter
import csv
from dataclasses import dataclass
from datetime import datetime, timezone
import json
import math
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
import time

from support import HERE, ROOT
from support.build import ensure_executable
from support.inputs import LARGE_DATASET_MIN_POINTS
from support.runtime import digest, measure

TYPES = ("free", "cyclic", "interval", "non-interval")
CLASSIFICATION = "bigraded-minimal-joins-v1"
FIELDS = ("summand_index", "aida_type", "checked_type", "input_generators", "input_relations",
          "input_sha256", "status", "wall_seconds", "output_generators", "output_relations",
          "file", "sha256", "stdout", "stderr", "error")
CRC_SUMS = HERE / "data/harvard_decompositions"
AIDA_FIELDS = ("source_summand", "status", "wall_seconds", "input_sha256", "file", "sha256",
               "summands", "stdout", "stderr", "error")
COMPONENT_FIELDS = ("index", "source_summand", "component", "aida_type", "checked_type",
                    "generators", "relations", "nonzeros", "file", "sha256")


@dataclass
class Presentation:
    text: str
    births: list
    columns: list

    def kind(self):
        # Exact for MINIMAL, INDECOMPOSABLE bigraded F2 modules, as supplied by
        # AIDA. See the criterion and its assumptions in experiments/README.md.
        if len(self.births) == 1:
            return "cyclic" if self.columns else "free"
        order = sorted(range(len(self.births)), key=self.births.__getitem__)
        pairs = {(frozenset(boundary), grade) for grade, boundary in self.columns if len(boundary) == 2}
        for left, right in zip(order, order[1:]):
            a, b = self.births[left], self.births[right]
            if not (a[0] < b[0] and a[1] > b[1]):
                return "non-interval"
            if (frozenset((left, right)), (b[0], a[1])) not in pairs:
                return "non-interval"
        return "interval"


def read_presentation(stream, *, minimal=False):
    header = [stream.readline() for _ in range(3)]
    if [line.strip() for line in header[:2]] != ["scc2020", "2"]:
        raise ValueError("Expected a two-parameter scc2020 presentation")
    sizes = list(map(int, header[2].split()))
    if len(sizes) != 3 or min(sizes) < 0 or sizes[2] != 0:
        raise ValueError("Expected relation/generator/zero SCC counts")
    relations, generators, _ = sizes
    lines = [stream.readline() for _ in range(relations + generators)]
    parsed = []
    for line in lines:
        parts = line.split(";")
        if len(parts) != 2:
            raise ValueError("Missing or malformed SCC column")
        grade = tuple(map(float, parts[0].split()))
        boundary = list(map(int, parts[1].split()))
        if len(grade) != 2 or not all(map(math.isfinite, grade)) or len(set(boundary)) != len(boundary):
            raise ValueError("Invalid SCC grade or repeated F2 entry")
        parsed.append((grade, boundary))
    if any(boundary for _, boundary in parsed[relations:]):
        raise ValueError("Generator columns must have empty boundaries")
    births = [grade for grade, _ in parsed[relations:]]
    columns = parsed[:relations]
    for grade, boundary in columns:
        if not boundary:
            raise ValueError("Zero relation column in a presentation")
        for entry in boundary:
            if not 0 <= entry < generators or any(births[entry][a] > grade[a] for a in range(2)):
                raise ValueError("Invalid row index or inhomogeneous SCC relation")
            if minimal and births[entry] == grade:
                raise ValueError("AIDA input must contain minimal presentations (found a degree-zero unit)")
    return Presentation("".join(header + lines), births, columns)


def summands(path):
    """Stream and validate one block at a time; ordinary SCC input is rejected."""
    with path.open() as stream:
        if stream.readline().strip() != "scc2020sum":
            raise ValueError("Input must be an AIDA scc2020sum decomposition, not an ordinary SCC")
        count = int(stream.readline())
        if count < 0:
            raise ValueError("Negative summand count")
        for number in range(1, count + 1):
            kind = ""
            while not kind:
                line = stream.readline()
                if not line:
                    raise ValueError(f"Truncated decomposition at summand {number}")
                kind = line.strip()
            if kind not in TYPES:
                raise ValueError(f"Unknown AIDA type at summand {number}: {kind}")
            try:
                module = read_presentation(stream, minimal=True)
                if not module.births:
                    raise ValueError("An indecomposable summand cannot be zero")
                if not module.columns and len(module.births) != 1:
                    raise ValueError("A free indecomposable must have one generator")
            except ValueError as error:
                raise ValueError(f"Summand {number}: {error}") from error
            yield number, kind, module
        if stream.read().strip():
            raise ValueError("Unexpected trailing content after the declared summands")


def inspect_decomposition(path):
    reported, checked, corrections = Counter(), Counter(), []
    lower, upper = [math.inf] * 2, [-math.inf] * 2
    for number, kind, module in summands(path):
        certified = module.kind()
        reported[kind] += 1
        checked[certified] += 1
        if kind != certified:
            corrections.append(dict(summand_index=number, reported=kind, certified=certified))
        for grade in (*module.births, *(grade for grade, _ in module.columns)):
            for axis in range(2):
                lower[axis] = min(lower[axis], grade[axis])
                upper[axis] = max(upper[axis], grade[axis])
    return dict(summands=sum(checked.values()), aida_types=dict(reported), checked_types=dict(checked),
                classification=CLASSIFICATION, classification_corrections=corrections,
                bounding_box_sides=[upper[a] - lower[a] if reported else 0 for a in range(2)])


def write_json(path, value):
    temporary = path.with_suffix(".json.tmp")
    temporary.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n")
    temporary.replace(path)


def redecompose(directory, aida, args, summary):
    """Called only after phase 1 is complete. Preserve every component and multiplicity."""
    for name in ("decompositions", "indecomposables"):
        (directory / name).mkdir()
    with (directory / "index.csv").open() as stream:
        inputs = [row for row in csv.DictReader(stream) if int(row["output_generators"]) > 0]
    body = directory / "all_indecomposables.body.part"
    with body.open("w") as collection, (directory / "aida_index.csv").open("w", newline="") as index, \
            (directory / "indecomposables.csv").open("w", newline="") as components:
        writer = csv.DictWriter(index, fieldnames=AIDA_FIELDS)
        writer.writeheader()
        component_writer = csv.DictWriter(components, fieldnames=COMPONENT_FIELDS)
        component_writer.writeheader()
        for parent in inputs:
            number = int(parent["summand_index"])
            source = directory / parent["file"]
            if digest(source) != parent["sha256"]:
                raise ValueError(f"Pruned input changed before AIDA: {source}")
            output = directory / "decompositions" / f"summand_{number:06d}.sccsum"
            partial = output.with_suffix(".sccsum.part")
            stdout = directory / "logs" / f"summand_{number:06d}_aida.log"
            stderr = stdout.with_suffix(".err")
            print(f"AIDA {summary['aida_completed'] + 1}/{len(inputs)}: source summand {number}", flush=True)
            command = [str(aida), str(source), "-o", str(partial), "-n", str(args.threads), "-r", "-p"]
            status, seconds, error = measure(command, stdout, stderr, args.timeout or math.inf)
            row = dict(source_summand=number, status=status, wall_seconds=seconds,
                       input_sha256=parent["sha256"], stdout=str(stdout.relative_to(directory)),
                       stderr=str(stderr.relative_to(directory)), error=error)
            summary["aida_process_wall_seconds"] += seconds
            count, births, relations = 0, Counter(), Counter()
            if status == "ok":
                try:
                    for component, kind, module in summands(partial):
                        certified = module.kind()
                        path = directory / "indecomposables" / f"summand_{number:06d}_component_{component:06d}.scc"
                        path.write_text(module.text)
                        component_writer.writerow(dict(index=summary["indecomposables"] + component,
                            source_summand=number, component=component, aida_type=kind, checked_type=certified,
                            generators=len(module.births), relations=len(module.columns),
                            nonzeros=sum(len(boundary) for _, boundary in module.columns),
                            file=str(path.relative_to(directory)), sha256=digest(path)))
                        collection.write(f"\n{certified}\n{module.text}")
                        births.update(module.births)
                        relations.update(grade for grade, _ in module.columns)
                        count += 1
                    with source.open() as stream:
                        original = read_presentation(stream, minimal=True)
                    if births != Counter(original.births) or relations != Counter(grade for grade, _ in original.columns):
                        raise ValueError("AIDA output does not account for the input's minimal generator/relation degrees")
                    if digest(source) != parent["sha256"]:
                        raise ValueError("Pruned input changed during AIDA")
                    partial.replace(output)
                    row.update(file=str(output.relative_to(directory)), sha256=digest(output), summands=count)
                except (OSError, ValueError) as failure:
                    row.update(status="error", error=str(failure))
            writer.writerow(row)
            index.flush()
            components.flush()
            collection.flush()
            if row["status"] != "ok":
                raise RuntimeError(f"AIDA stopped at source summand {number}: {row['error']}. See {stdout} and {stderr}")
            summary["aida_completed"] += 1
            summary["indecomposables"] += count
            write_json(directory / "summary.json", summary)
    combined = directory / "all_indecomposables.sccsum.part"
    with combined.open("w") as output, body.open() as stream:
        output.write(f"scc2020sum\n{summary['indecomposables']}\n")
        shutil.copyfileobj(stream, output)
    combined.replace(directory / "all_indecomposables.sccsum")
    body.unlink()


def run(args):
    source = args.input.resolve()
    source_hash = digest(source)
    info = inspect_decomposition(source)  # Validate the WHOLE input before starting any pruning.
    epsilon = args.epsilon_vector
    if epsilon is None:
        epsilon = ([args.epsilon] * 2 if args.epsilon is not None else
                   [side * (args.epsilon_percent / 100) for side in info["bounding_box_sides"]])
    if any(not math.isfinite(2 * value) or value < 0 for value in epsilon):
        raise ValueError("Epsilon and 2*epsilon must be finite and nonnegative")
    if digest(source) != source_hash:
        raise ValueError("Input changed during validation")
    worker = ensure_executable(args.lopper)
    help_text = subprocess.run([str(worker), "--help"], capture_output=True, text=True, check=True, timeout=10).stdout
    if "prune a 2-parameter persistence module" not in help_text or "--epsilon-vector" not in help_text:
        raise ValueError("Use a current two-parameter lopper executable")
    aida = ensure_executable(args.aida)
    aida_help = subprocess.run([str(aida), "--help"], capture_output=True, text=True, check=True, timeout=10).stdout
    if "--threads" not in aida_help:
        raise ValueError("Use the current multithreaded AIDA executable")
    directory = (args.output_dir or HERE / "results" / "noninterval_pruning" /
                 (source.stem + "_" + datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S.%fZ"))).resolve()
    directory.mkdir(parents=True, exist_ok=False)  # Never overwrite an earlier experiment.
    for name in ("modules", "logs"):
        (directory / name).mkdir()
    settings = dict(input=str(source), input_sha256=source_hash, epsilon_vector=epsilon,
                    epsilon_percent=args.epsilon_percent, epsilon_scaling="one common vector for all summands",
                    pruning_shift=[2 * value for value in epsilon], threads=args.threads,
                    timeout_seconds=args.timeout, memory_limit_mb=args.memory_limit_mb,
                    lopper=str(worker), lopper_sha256=digest(worker), lopper_help=help_text,
                    aida=str(aida), aida_sha256=digest(aida), aida_help=aida_help,
                    runner_sha256=digest(Path(__file__)), **info)
    write_json(directory / "settings.json", settings)
    selected = info["checked_types"].get("non-interval", 0)
    print(f"{selected} non-interval summands; {len(info['classification_corrections'])} AIDA label corrections; "
          f"common epsilon={epsilon}\nOutput: {directory}", flush=True)
    summary = dict(status="running", phase="pruning", selected=selected, completed=0, zero=0, nonzero=0,
                   pruning_process_wall_seconds=0.0, aida_process_wall_seconds=0.0,
                   aida_completed=0, indecomposables=0, module_list="modules.txt",
                   pruning_started_utc=datetime.now(timezone.utc).isoformat())
    write_json(directory / "summary.json", summary)
    started = time.perf_counter()
    try:
        with tempfile.TemporaryDirectory(dir=directory, prefix="work-") as temporary, \
                (directory / "index.csv").open("w", newline="") as index, \
                (directory / "modules.txt").open("w") as module_list:
            writer = csv.DictWriter(index, fieldnames=FIELDS)
            writer.writeheader()
            for number, kind, module in summands(source):
                if module.kind() != "non-interval":
                    continue
                stem = f"summand_{number:06d}_pruned"
                input_path = Path(temporary) / "input.scc"
                input_path.write_text(module.text)
                output = directory / "modules" / (stem + ".scc")
                partial = output.with_suffix(".scc.part")
                stdout, stderr = directory / "logs" / (stem + ".log"), directory / "logs" / (stem + ".err")
                command = [str(worker), str(input_path), "--epsilon-vector", *map(repr, epsilon),
                           "--threads", str(args.threads), "--memory-limit-mb", str(args.memory_limit_mb),
                           "--profile", "-o", str(partial)]
                row = dict(summand_index=number, aida_type=kind, checked_type="non-interval",
                           input_generators=len(module.births), input_relations=len(module.columns),
                           input_sha256=digest(input_path), stdout=str(stdout.relative_to(directory)),
                           stderr=str(stderr.relative_to(directory)))
                print(f"Pruning {summary['completed'] + 1}/{selected}: source summand {number}", flush=True)
                status, seconds, error = measure(command, stdout, stderr, args.timeout or math.inf)
                row.update(status=status, wall_seconds=seconds, error=error)
                summary["pruning_process_wall_seconds"] += seconds
                if status == "ok":
                    try:
                        with partial.open() as stream:
                            pruned = read_presentation(stream, minimal=True)
                            if stream.read().strip():
                                raise ValueError("Trailing content in pruned presentation")
                        partial.replace(output)
                        row.update(output_generators=len(pruned.births), output_relations=len(pruned.columns),
                                   file=str(output.relative_to(directory)), sha256=digest(output))
                    except (OSError, ValueError) as failure:
                        row.update(status="error", error=str(failure))
                writer.writerow(row)
                index.flush()
                if row["status"] != "ok":
                    raise RuntimeError(f"Stopped at summand {number}: {row['error']}. See {stdout} and {stderr}")
                summary["completed"] += 1
                summary["zero" if not pruned.births else "nonzero"] += 1
                if pruned.births:
                    module_list.write(row["file"] + "\n")
                    module_list.flush()
                write_json(directory / "summary.json", summary)
            if digest(source) != source_hash:
                raise ValueError("Input changed during pruning; these results must not be used as a complete experiment")
        summary.update(pruning_phase_wall_seconds=time.perf_counter() - started,
                       pruning_finished_utc=datetime.now(timezone.utc).isoformat(), phase="aida",
                       aida_started_utc=datetime.now(timezone.utc).isoformat())
        write_json(directory / "summary.json", summary)
        aida_start = time.perf_counter()
        try:
            redecompose(directory, aida, args, summary)
        finally:
            summary["aida_phase_wall_seconds"] = time.perf_counter() - aida_start
        summary.update(status="complete", phase="complete", aida_finished_utc=datetime.now(timezone.utc).isoformat(),
                       collection="all_indecomposables.sccsum", collection_sha256=digest(directory / "all_indecomposables.sccsum"))
    except BaseException as error:
        summary.update(status="interrupted" if isinstance(error, KeyboardInterrupt) else "failed", error=str(error))
        raise
    finally:
        summary["wall_seconds"] = time.perf_counter() - started
        write_json(directory / "summary.json", summary)
    print(f"Saved {summary['indecomposables']} indecomposables from {summary['nonzero']} nonzero prunings; "
          f"{summary['zero']} zero outputs. Pruning {summary['pruning_process_wall_seconds']:.3f}s; "
          f"AIDA {summary['aida_process_wall_seconds']:.3f}s (process wall times).", flush=True)
    return directory


def run_colorectal(args):
    inputs = []
    for path in args.decomposition_dir.resolve().glob("HarvardCRC1_097_CD45_crop_*_H1.sccsum"):
        match = re.fullmatch(r"HarvardCRC1_097_CD45_crop_(\d+)_H1.sccsum", path.name)
        if match and int(match[1]) <= args.colorectal_max_points:
            inputs.append((int(match[1]), path))
    inputs.sort()
    expected = [20 * 2 ** power for power in range(14) if 20 * 2 ** power <= args.colorectal_max_points]
    if not expected or [n for n, _ in inputs] != expected:
        raise ValueError(f"Expected every doubling crop through {args.colorectal_max_points}: {expected}")
    if any(n >= LARGE_DATASET_MIN_POINTS for n, _ in inputs):
        bounded = ensure_executable(args.large_lopper)
        help_text = subprocess.run([str(bounded), "--help"], capture_output=True, text=True, check=True, timeout=10).stdout
        if "Relation reducers: streamed/bounded" not in help_text:
            raise ValueError("--large-lopper must select a PRUNING_LARGE_DATASETS=ON build")
    directory = (args.output_dir or HERE / "results/noninterval_pruning" /
                 ("colorectal_" + datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S.%fZ"))).resolve()
    directory.mkdir(parents=True, exist_ok=False)
    status = dict(status="running", datasets=len(inputs), completed=0, threads=args.threads,
                  large_dataset_min_points=LARGE_DATASET_MIN_POINTS,
                  order="increasing point count; pruning then AIDA within each crop")
    write_json(directory / "batch_summary.json", status)
    fields = ("n_points", "status", "directory", "selected", "zero", "nonzero", "indecomposables",
              "pruning_process_wall_seconds", "aida_process_wall_seconds", "pruning_phase_wall_seconds", "aida_phase_wall_seconds")
    try:
        with (directory / "results.csv").open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=fields, extrasaction="ignore")
            writer.writeheader()
            for size, source in inputs:
                case = argparse.Namespace(**vars(args))
                case.input, case.output_dir = source, directory / f"crop_{size}"
                # The low-memory policy follows the existing colorectal runtime experiment.
                if size >= LARGE_DATASET_MIN_POINTS:
                    case.lopper = args.large_lopper
                print(f"CROP {size}: two phases, {args.threads} workers per process", flush=True)
                try:
                    run(case)
                finally:
                    report = case.output_dir / "summary.json"
                    row = json.loads(report.read_text()) if report.exists() else dict(status="failed")
                    writer.writerow(dict(row, n_points=size, directory=str(case.output_dir)))
                    stream.flush()
                status["completed"] += 1
                write_json(directory / "batch_summary.json", status)
        status["status"] = "complete"
    except BaseException as error:
        status.update(status="interrupted" if isinstance(error, KeyboardInterrupt) else "failed", error=str(error))
        raise
    finally:
        write_json(directory / "batch_summary.json", status)
    return directory


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path, nargs="?", help="One AIDA .sccsum file of minimal indecomposables over F2")
    parser.add_argument("--colorectal-max-points", type=int, help="Run all colorectal crops in increasing size through N (163840 for all)")
    parser.add_argument("--decomposition-dir", type=Path, default=CRC_SUMS, help="Crop decomposition directory (default: experiments/data/harvard_decompositions)")
    scale = parser.add_mutually_exclusive_group(required=True)
    scale.add_argument("--epsilon", type=float, help="Absolute diagonal epsilon (same value on both axes)")
    scale.add_argument("--epsilon-vector", type=float, nargs=2, metavar=("RADIUS", "CODENSITY"), help="Absolute epsilon on each axis")
    scale.add_argument("--epsilon-percent", type=float, help="Percentage of each WHOLE decomposition bounding-box side")
    parser.add_argument("--threads", type=int, default=12, help="Workers for pruning and AIDA, one process at a time (default: 12)")
    parser.add_argument("--lopper", type=Path, default=ROOT / "build/lopper", help="Pruning executable; uses its production defaults")
    parser.add_argument("--large-lopper", type=Path, default=ROOT / "build/large-dataset-runtime/lopper", help="Bounded-reducer executable for colorectal crops with >=20000 points")
    parser.add_argument("--aida", type=Path, default=ROOT / "build/aida/aida", help="AIDA executable; builds the default path if missing")
    parser.add_argument("--output-dir", type=Path, help="New directory; default: experiments/results/noninterval_pruning/<input>_<timestamp>")
    parser.add_argument("--timeout", type=float, help="Optional seconds per summand (default: unlimited)")
    parser.add_argument("--memory-limit-mb", type=float, default=0, help="Optional pruning-process memory guard in MiB (default: 0, disabled; AIDA has no memory guard)")
    args = parser.parse_args(argv)
    if (args.input is None) == (args.colorectal_max_points is None):
        parser.error("Choose one input .sccsum or --colorectal-max-points N")
    values = [value for value in (args.epsilon, args.epsilon_percent, args.memory_limit_mb) if value is not None]
    values += args.epsilon_vector or []
    if any(not math.isfinite(value) or value < 0 for value in values) or args.threads < 1:
        parser.error("Epsilon/memory must be finite and nonnegative; threads must be positive")
    if args.timeout is not None and (not math.isfinite(args.timeout) or args.timeout <= 0):
        parser.error("Timeout must be finite and positive")
    return run(args) if args.input is not None else run_colorectal(args)


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, RuntimeError, subprocess.SubprocessError) as error:
        sys.exit(str(error))
