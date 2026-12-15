from dataclasses import dataclass


@dataclass(frozen=True)
class Resources:
    """Scheduler limits for one calling target with one core."""

    memory_gib: int = 4
    walltime: str = "24:00:00"

    def __post_init__(self):
        if type(self.memory_gib) is not int or self.memory_gib < 1:
            raise ValueError("memory_gib must be a positive integer")
