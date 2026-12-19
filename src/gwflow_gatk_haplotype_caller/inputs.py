from dataclasses import dataclass
from pathlib import Path

try:
    from gwflow.authoring.workflow import RetainedOutput
except ModuleNotFoundError as error:
    if error.name != "gwflow.authoring":
        raise
    from gwflow.workflow import RetainedOutput  # gwflow 1.1.0


@dataclass(frozen=True)
class AlignmentInputs:
    """A sorted CRAM and CRAI, plus the matching FASTA, FAI, and sequence dictionary."""

    cram: str | Path | RetainedOutput
    crai: str | Path | RetainedOutput
    reference: str | Path | RetainedOutput
    fai: str | Path | RetainedOutput
    sequence_dict: str | Path | RetainedOutput

    def __post_init__(self):
        for name in ("cram", "crai", "reference", "fai", "sequence_dict"):
            value = getattr(self, name)
            if isinstance(value, RetainedOutput):
                continue
            if not isinstance(value, (str, Path)) or not Path(value).name:
                raise ValueError(f"{name} must be a file path or a retained gwflow output")
