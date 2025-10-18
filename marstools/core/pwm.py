"""Position Weight Matrix (PWM) operations and utilities."""

from typing import Dict, List
from pathlib import Path

from ..exceptions import InvalidMemeFormatError, MotifNotFoundError
from ..logger import get_logger

logger = get_logger('core.pwm')


class PWM:
    """Position Weight Matrix representation and operations."""

    def __init__(self, matrix: Dict[str, List[float]], name: str = ""):
        """Initialize PWM.

        Args:
            matrix: Dictionary with keys 'A', 'C', 'G', 'T' and list values
            name: Optional name for the PWM

        Raises:
            ValueError: If matrix format is invalid
        """
        self.matrix = matrix
        self.name = name
        self._validate()

    def _validate(self) -> None:
        """Validate PWM format."""
        required_keys = {'A', 'C', 'G', 'T'}
        if set(self.matrix.keys()) != required_keys:
            raise ValueError(f"PWM must have keys {required_keys}, got {set(self.matrix.keys())}")

        lengths = [len(v) for v in self.matrix.values()]
        if len(set(lengths)) != 1:
            raise ValueError(f"All PWM columns must have same length, got {lengths}")

    @property
    def length(self) -> int:
        """Get PWM length."""
        return len(self.matrix['A'])

    def reverse_complement(self) -> 'PWM':
        """Generate reverse complement PWM.

        Returns:
            New PWM instance with reverse complement
        """
        rc_matrix = {
            'A': list(reversed(self.matrix['T'])),
            'C': list(reversed(self.matrix['G'])),
            'G': list(reversed(self.matrix['C'])),
            'T': list(reversed(self.matrix['A']))
        }
        return PWM(rc_matrix, name=f"{self.name}_RC")

    @classmethod
    def from_meme_file(cls, meme_path: Path, motif_name: str = "MOTIF") -> 'PWM':
        """Load PWM from MEME format file.

        Args:
            meme_path: Path to MEME file
            motif_name: Name of motif to extract

        Returns:
            PWM instance

        Raises:
            MotifNotFoundError: If motif not found
            InvalidMemeFormatError: If file format is invalid
        """
        pwm_dict = {
            "A": [],
            "C": [],
            "G": [],
            "T": []
        }
        flag = 0
        check = 0
        width = 0
        name = ""

        try:
            with open(meme_path, "r") as f:
                for line in f:
                    if line.startswith('MOTIF'):
                        if line.split()[1] == motif_name or motif_name == "MOTIF":
                            name = line.split()[1]
                            flag = 1

                    if "letter-probability" in line and flag == 1:
                        width = int(line.split()[5])
                        flag = 2
                        continue

                    if flag == 2 and check < width:
                        if line.strip() == "":
                            continue
                        words = line.split()
                        if len(words) >= 4:
                            pwm_dict["A"].append(float(words[0]))
                            pwm_dict["C"].append(float(words[1]))
                            pwm_dict["G"].append(float(words[2]))
                            pwm_dict["T"].append(float(words[3]))
                            check += 1

                    if check == width and flag == 2:
                        break

        except FileNotFoundError:
            raise InvalidMemeFormatError(f"MEME file not found: {meme_path}")
        except (ValueError, IndexError) as e:
            raise InvalidMemeFormatError(f"Error parsing MEME file: {e}")

        if not name:
            raise MotifNotFoundError(f"Motif '{motif_name}' not found in {meme_path}")

        logger.info(f"Loaded PWM '{name}' with length {len(pwm_dict['A'])} from {meme_path}")
        return cls(pwm_dict, name=name)

    def to_dict(self) -> Dict[str, List[float]]:
        """Convert PWM to dictionary format.

        Returns:
            Dictionary representation of PWM
        """
        return self.matrix.copy()

    def __repr__(self) -> str:
        return f"PWM(name='{self.name}', length={self.length})"

    def __str__(self) -> str:
        return self.__repr__()
