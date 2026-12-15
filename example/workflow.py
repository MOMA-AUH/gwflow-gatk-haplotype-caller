import os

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
        image=os.environ.get("WORKFLOW_SIF"),
    ),
    alias="variants",
    key="example",
    result_dir="variants",
)
vcf = calls.outputs["vcf"]
tbi = calls.outputs["tbi"]
