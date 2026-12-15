import json
import shlex
from importlib.resources import files
from pathlib import Path

from gwflow import Task, task_template

from .inputs import AlignmentInputs
from .resources import Resources


def _image(path):
    if path is not None:
        path = Path(path)
        if not path.is_absolute() or not path.name:
            raise ValueError("image must be an absolute path to a staged SIF")
        return path
    manifest = json.loads(files(__package__).joinpath("image-manifest.json").read_text())
    if not manifest:
        raise ValueError("This build has no published image. Pass image= with an absolute SIF path.")
    return manifest["runtime"]["registry_ref"]


@task_template
def haplotype_caller(
    *,
    alignment: AlignmentInputs,
    resources: Resources = Resources(),
    image: str | Path | None = None,
) -> Task:
    """Call germline variants and retain a BGZF-compressed VCF and Tabix index."""
    if not isinstance(alignment, AlignmentInputs):
        raise TypeError("Expected AlignmentInputs")
    if not isinstance(resources, Resources):
        raise TypeError("Expected Resources")
    staged = {
        "alignment.cram": alignment.cram,
        "alignment.cram.crai": alignment.crai,
        "reference.fa": alignment.reference,
        "reference.fa.fai": alignment.fai,
        "reference.dict": alignment.sequence_dict,
    }
    inputs = list(staged.values())
    vcf = "variants.vcf.gz"
    index = f"{vcf}.tbi"
    task = Task(inputs=inputs)
    target = task.target(
        "call",
        inputs=inputs,
        stage_as=staged,
        outputs=[vcf, index],
        cores=1,
        memory=f"{resources.memory_gib}g",
        walltime=resources.walltime,
        image=_image(image),
    )
    # Leave one quarter of the allocation for native memory and other JVM overhead.
    java_options = f"-Xmx{resources.memory_gib * 768}m -XX:ActiveProcessorCount=1"
    target << shlex.join([
        "micromamba", "run", "-p", "/opt/conda/envs/runtime",
        "gatk", "--java-options", java_options, "HaplotypeCaller",
        "-R", "reference.fa", "-I", "alignment.cram", "--read-index", "alignment.cram.crai",
        "-O", vcf, "--emit-ref-confidence", "NONE",
        "--create-output-variant-index", "true", "--native-pair-hmm-threads", "1",
    ])
    task.retain("vcf", source=target.output(vcf), path=vcf)
    task.retain("tbi", source=target.output(index), path=index)
    return task
