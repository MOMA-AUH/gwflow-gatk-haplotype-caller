"""Exercise the same workflow a user runs, against a fresh Conda installation."""

import argparse
import gzip
import hashlib
import json
import os
import platform
import random
import shutil
import subprocess
import sys
import time
from importlib.metadata import version
from importlib.resources import files
from pathlib import Path

from gwf.backends.local import get_socket_path

ROOT = Path(__file__).resolve().parents[2]
GWFLOW = Path(sys.prefix, "bin", "gwflow")
TASK = "variants__example"
POSITIONS = (301, 321)
SAMPLE = "fixture"


def gwflow(*args):
    return subprocess.run([GWFLOW, "-b", "local", *args], text=True, check=True,
                          stdout=subprocess.PIPE if "--json" in args else None)


def status():
    row, = json.loads(gwflow("status", TASK, "--json").stdout)["tasks"]
    return row


def make_alignment(work, runtime, reference, *, alternates):
    sam = [
        "@HD\tVN:1.6\tSO:coordinate",
        f"@SQ\tSN:chr1\tLN:{len(reference)}",
        f"@RG\tID:rg1\tSM:{SAMPLE}\tPL:ILLUMINA",
    ]
    haplotype = list(reference)
    for position, base in alternates.items():
        haplotype[position - 1] = base
    sequence = "".join(haplotype)
    for i, start in enumerate(range(240, 280)):
        bases = sequence[start:start + 100]
        flag = 16 if i % 2 else 0
        sam.append(f"read{i}\t{flag}\tchr1\t{start + 1}\t60\t100M\t*\t0\t0\t"
                   f"{bases}\t{'I' * len(bases)}\tRG:Z:rg1")
    (work / "reads.sam").write_text("\n".join(sam) + "\n")
    samtools = [*runtime, "samtools"]
    subprocess.run([*samtools, "view", "-C", "--output-fmt-option", "version=3.0",
                    "-T", "reference.fa", "-o", "alignment.cram", "reads.sam"], check=True)
    subprocess.run([*samtools, "index", "alignment.cram", "alignment.cram.crai"], check=True)


def exercise(work, image):
    runtime = [
        "apptainer", "exec", "--cleanenv", "--bind", f"{work}:/fixture", "--pwd", "/fixture",
        image, "micromamba", "run", "-p", "/opt/conda/envs/runtime",
    ]
    result = Path("results/variants/variants.vcf.gz")

    def run(expected_variants):
        gwflow("run", TASK)
        gwflow("wait", TASK, "--interval", "1", "--timeout", "600")
        assert (work / f"{result}.tbi").is_file()
        with gzip.open(work / result, "rt") as stream:
            lines = stream.read().splitlines()
        assert lines[0].startswith("##fileformat=VCF"), lines
        header, = (line for line in lines if line.startswith("#CHROM\t"))
        assert header.split("\t")[9:] == [SAMPLE], header
        variants = [line.split("\t") for line in lines if not line.startswith("#")]
        assert [(row[0], int(row[1]), row[3], row[4]) for row in variants] == expected_variants, variants
        if expected_variants:
            position = POSITIONS[-1]
            region = f"chr1:{position}-{position}"
            selected = subprocess.check_output([*runtime, "tabix", result, region], text=True)
            assert selected.splitlines() == ["\t".join(variants[-1])], selected
        else:
            subprocess.run([*runtime, "tabix", "-l", result], check=True)
        assert all(path.read_bytes() == contents for path, contents in sidecars.items())
        row = status()
        assert row["next_action"] == "reuse" and row["attempt_id"], row
        return row["attempt_id"]

    reference = "".join(random.Random(1).choices("ACGT", k=600))
    (work / "reference.fa").write_text(f">chr1\n{reference}\n")
    subprocess.run([*runtime, "samtools", "faidx", "reference.fa"], check=True)
    subprocess.run([*runtime, "gatk", "CreateSequenceDictionary", "-R", "reference.fa", "-O", "reference.dict"],
                   check=True)
    sidecar_paths = [work / "reference.fa.fai", work / "reference.dict"]
    sidecars = {path: path.read_bytes() for path in sidecar_paths}
    alternates = {position: "A" if reference[position - 1] != "A" else "C" for position in POSITIONS}
    expected = [("chr1", position, reference[position - 1], alt) for position, alt in alternates.items()]
    make_alignment(work, runtime, reference, alternates=alternates)
    first = run(expected)
    gwflow("clean", TASK, "--delete")
    assert status()["next_action"] == "reuse"
    assert run(expected) == first
    make_alignment(work, runtime, reference, alternates={})
    assert status()["next_action"] == "run"
    second = run([])
    assert first != second
    return {"initial_attempt": first, "changed_attempt": second}


def setup(work, image):
    shutil.copy(ROOT / "example" / "workflow.py", work)
    package = files("gwflow_gatk_haplotype_caller")
    assert Path(package).resolve().is_relative_to(Path(sys.prefix).resolve())
    manifest = json.loads(package.joinpath("image-manifest.json").read_text())
    with image.open("rb") as stream:
        sha = hashlib.file_digest(stream, "sha256").hexdigest()
    if manifest:
        assert manifest["runtime"]["sif_sha256"] == sha
    return {
        "gwflow": version("gwflow"),
        "package": version("gwflow-gatk-haplotype-caller"),
        "sif_sha256": sha,
        "image_registry_ref": manifest.get("runtime", {}).get("registry_ref"),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--image", required=True, type=Path, help="Path to the cluster's Apptainer runtime SIF")
    parser.add_argument("--workdir", required=True, type=Path, help="Empty or new scratch directory")
    args = parser.parse_args()
    if not __debug__:
        parser.error("The fixture requires Python assertions enabled")
    if platform.system() != "Linux" or platform.machine() != "x86_64" or sys.version_info[:2] != (3, 12):
        parser.error("Use native x86-64 Linux with Python 3.12")
    image = args.image.resolve(strict=True)
    if not image.is_file():
        parser.error("--image must name a local SIF file")
    if not os.access(GWFLOW, os.X_OK) or not shutil.which("apptainer"):
        parser.error("Install gwflow in the active Python environment and put apptainer on PATH")
    work = args.workdir.resolve()
    work.mkdir(parents=True, exist_ok=True)
    if any(work.iterdir()):
        parser.error("--workdir must be empty")
    os.chdir(work)
    evidence = setup(work, image)
    if evidence["image_registry_ref"]:
        os.environ.pop("WORKFLOW_SIF", None)
        cache = work / "image-cache"
        os.environ["GWFLOW_IMAGE_CACHE"] = str(cache)
    else:
        os.environ["WORKFLOW_SIF"] = str(image)
    gwflow("config", "set", "backend", "local")
    with (work / "workers.log").open("w") as log:
        worker = subprocess.Popen([GWFLOW, "-b", "local", "workers", "-n", "2", "--max-memory", "4g"],
                                  stdout=log, stderr=subprocess.STDOUT)
        try:
            socket = get_socket_path(str(work))
            deadline = time.monotonic() + 30
            while not socket.is_socket():
                if worker.poll() is not None or time.monotonic() > deadline:
                    raise RuntimeError(f"Local worker startup failed. See {work / 'workers.log'}")
                time.sleep(0.1)
            evidence.update(exercise(work, image))
            if evidence["image_registry_ref"]:
                cached, = cache.glob("*.sif")
                with cached.open("rb") as stream:
                    evidence["cached_sif_sha256"] = hashlib.file_digest(stream, "sha256").hexdigest()
                assert evidence["cached_sif_sha256"] == evidence["sif_sha256"], cached
        finally:
            worker.terminate()
            worker.wait(timeout=30)
    (work / "fixture-evidence.json").write_text(json.dumps(evidence, indent=2) + "\n")
    print(f"Fixture passed. Results and logs are in {work}")


if __name__ == "__main__":
    main()
