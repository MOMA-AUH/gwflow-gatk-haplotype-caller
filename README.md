# gwflow-gatk-haplotype-caller

`haplotype_caller` runs GATK HaplotypeCaller on a sample's coordinate-sorted
CRAM and its CRAI. Supply the matching uncompressed reference FASTA, FASTA index
(`.fai`), and sequence dictionary (`.dict`). The task uses GATK's default calling
settings and retains a coordinate-sorted, BGZF-compressed, variants-only
`variants.vcf.gz` and its Tabix index `variants.vcf.gz.tbi`.

## Use in a workflow

Pass file paths or retained gwflow outputs.

```python
from gwflow import Workflow
from gwflow_gatk_haplotype_caller import AlignmentInputs, haplotype_caller

gwf = Workflow()
calls = gwf.task(
    haplotype_caller(
        alignment=AlignmentInputs(
            cram="alignment.cram",
            crai="alignment.cram.crai",
            reference="reference.fa",
            fai="reference.fa.fai",
            sequence_dict="reference.dict",
        ),
    ),
    key="sample",
    result_dir="variants/sample",
)
vcf = calls.outputs["vcf"]
tbi = calls.outputs["tbi"]
```

The job defaults to one core, 4 GiB of memory, and 24 hours. Pass
`resources=Resources(memory_gib=8, walltime="12:00:00")` to change the memory
or walltime. The JVM heap uses three quarters of the requested memory.

Install the package using the Conda command from its published release. Set
`GWFLOW_IMAGE_CACHE` to an absolute directory shared by the submission host
and workers when using the release's digest-pinned image. For a development
build, pass an absolute SIF path as `image=`.

Place `alignment.cram`, `alignment.cram.crai`, `reference.fa`,
`reference.fa.fai`, and `reference.dict` in the example directory. Set
`WORKFLOW_SIF` to the absolute SIF path for a development build. From that
directory, run `gwflow run --dry-run --details` with your configured backend.
After `gwflow run` and `gwflow wait`, the VCF and its Tabix index are
`variants.vcf.gz` and `variants.vcf.gz.tbi` in `results/variants/`. For local execution, start
`gwflow -b local workers -n 2 --max-memory 4g` there first, and pass `-b local`
before the other subcommands. [Example workflow](example/workflow.py)

## Build and test a checkout

Use x86-64 Linux, Python 3.12, Conda, and native Apptainer. On HPC, run
the fixture inside a compute allocation. Choose scratch space that allows
unprivileged builds and is visible to the workers.

```bash
conda env create -f environment.yml
conda activate gwflow-gatk-haplotype-caller-dev
scratch=$(mktemp -d)
(cd images/runtime && apptainer build --fakeroot "$scratch/runtime.sif" Apptainer.def)
bash scripts/build-package.sh "$scratch/package"
bash scripts/validate-package.sh "$scratch"/package/*.conda \
  "$scratch/runtime.sif" "$scratch/test" 1.2.1
```

For fast checks in the development environment, run
`PYTHONPATH=src python -m unittest discover -s tests/unit -v`.
The integration fixture calls known variants from a synthetic CRAM, checks
their coordinate order, and queries the VCF by region. It also checks that
gwflow reuses the output after cleanup and recomputes when the alignment
changes. [Release guide](docs/releasing.md)

## Change the runtime

One Apptainer image contains a single Conda environment with GATK, Java 17,
and Samtools. Commands activate the environment using
`micromamba run -p /opt/conda/envs/runtime`.
[Image definition](images/runtime/Apptainer.def) · [Conda environment](images/runtime/envs/runtime)

After changing the environment, regenerate its explicit SHA-256 lock on
x86-64 Linux with a fresh prefix, then rebuild and test the image.

```bash
env_dir=images/runtime/envs/runtime
scratch=$(mktemp -d)
CONDA_CHANNEL_PRIORITY=strict conda env create -p "$scratch/tools" -f "$env_dir/environment.yml"
conda list -p "$scratch/tools" --explicit --sha256 > "$env_dir/conda-linux-64.lock"
```
