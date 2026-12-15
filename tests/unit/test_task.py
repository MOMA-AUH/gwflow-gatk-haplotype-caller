import shlex
import unittest
from dataclasses import replace
from pathlib import Path

from gwflow import Task, Workflow, task_template
from gwflow_gatk_haplotype_caller import AlignmentInputs, Resources, haplotype_caller


ALIGNMENT = AlignmentInputs(
    cram="a file.cram",
    crai=Path("an index.crai"),
    reference="a reference.fasta",
    fai="a fasta index.fai",
    sequence_dict="a sequence dictionary.dict",
)
IMAGE = "/local/example.sif"


class HaplotypeCallerTests(unittest.TestCase):
    def test_validate_before_submission(self):
        for field in ("cram", "crai", "reference", "fai", "sequence_dict"):
            with self.subTest(field=field), self.assertRaisesRegex(ValueError, field):
                AlignmentInputs(**(vars(ALIGNMENT) | {field: ""}))
        with self.assertRaisesRegex(ValueError, "absolute"):
            haplotype_caller(alignment=ALIGNMENT, image="relative.sif")
        for memory in (True, 0, "4g"):
            with self.subTest(memory=memory), self.assertRaisesRegex(ValueError, "memory_gib"):
                Resources(memory_gib=memory)

    def test_staged_inputs_and_outputs(self):
        task = haplotype_caller(alignment=ALIGNMENT, image=IMAGE)
        target = task.targets["call"]
        self.assertEqual(str(target.image), IMAGE)
        self.assertEqual(target.stage_as, {
            "alignment.cram": ALIGNMENT.cram,
            "alignment.cram.crai": ALIGNMENT.crai,
            "reference.fa": ALIGNMENT.reference,
            "reference.fa.fai": ALIGNMENT.fai,
            "reference.dict": ALIGNMENT.sequence_dict,
        })
        self.assertEqual(task.inputs, list(target.stage_as.values()))
        self.assertEqual(target.inputs, task.inputs)
        vcf, tbi = "variants.vcf.gz", "variants.vcf.gz.tbi"
        self.assertEqual(target.outputs, [vcf, tbi])
        self.assertEqual(task.retained, {
            "vcf": (target.output(vcf), vcf),
            "tbi": (target.output(tbi), tbi),
        })
        command = shlex.split(target.spec)
        self.assertEqual(command[:5], ["micromamba", "run", "-p", "/opt/conda/envs/runtime", "gatk"])
        self.assertEqual(command[7], "HaplotypeCaller")
        self.assertIn("--emit-ref-confidence NONE", target.spec)
        self.assertIn("--create-output-variant-index true", target.spec)

    def test_resource_limits(self):
        resources = Resources(memory_gib=8, walltime="01:00:00")
        target = haplotype_caller(alignment=ALIGNMENT, resources=resources, image=IMAGE).targets["call"]
        self.assertEqual(target.options, {"cores": 1, "memory": "8g", "walltime": "01:00:00"})
        self.assertIn("-Xmx6144m", target.spec)

    def test_accepts_retained_alignment_outputs(self):
        @task_template
        def mapping():
            task = Task(inputs=[])
            target = task.target("align", inputs=[], outputs=["out.cram", "out.cram.crai"])
            task.retain("cram", source=target.output("out.cram"), path="out.cram")
            task.retain("crai", source=target.output("out.cram.crai"), path="out.cram.crai")
            return task

        workflow = Workflow()
        mapped = workflow.task(mapping())
        alignment = replace(ALIGNMENT, cram=mapped.outputs["cram"], crai=mapped.outputs["crai"])
        task = haplotype_caller(alignment=alignment, image=IMAGE)
        self.assertEqual(task.inputs, list(vars(alignment).values()))
        self.assertEqual(set(workflow.task(task).outputs), {"vcf", "tbi"})
