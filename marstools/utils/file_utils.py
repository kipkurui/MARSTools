"""File handling utilities for MARSTools."""

import errno
import os
from pathlib import Path
from typing import List, Optional, Union


def mkdir_p(path: Union[str, Path]) -> None:
    """Create directory with parents, similar to mkdir -p command.

    Doesn't raise error if directory already exists.

    Args:
        path: Directory path to create

    Example:
        >>> mkdir_p("/path/to/new/directory")
    """
    try:
        os.makedirs(path)
    except OSError as exc:
        if exc.errno == errno.EEXIST and os.path.isdir(path):
            pass
        else:
            raise


def tab2fasta(
    input_file: Union[str, Path],
    fasta_file: Union[str, Path],
    background_file: Union[str, Path],
    cutoff: int = 500
) -> None:
    """Convert tab-delimited file to FASTA format.

    Splits input sequences into foreground and background sets.
    The first 'cutoff' sequences go to the foreground file,
    remaining sequences go to the background file.

    Args:
        input_file: Input tab-delimited file path
        fasta_file: Output FASTA file for foreground sequences
        background_file: Output FASTA file for background sequences
        cutoff: Number of sequences for foreground (default: 500)

    File format:
        Tab-delimited with 2 or 3 columns:
        - 2 columns: name, sequence
        - 3 columns: name, score, sequence

    Example:
        >>> tab2fasta("peaks.txt", "foreground.fa", "background.fa", cutoff=500)
    """
    i = 0

    with open(input_file) as tab:
        with open(fasta_file, 'w') as fa:
            with open(background_file, 'w') as bg:
                for line in tab:
                    details = line.split()

                    # Determine sequence column based on number of columns
                    if len(details) == 2:
                        seq_pos = 1
                    else:
                        seq_pos = 2

                    # Write to foreground or background
                    if i < cutoff:
                        fa.write(f">{details[0]}\n{details[seq_pos]}\n")
                    else:
                        bg.write(f">{details[0]}\n{details[seq_pos]}\n")

                    i += 1


def load_sequences(
    file_path: Union[str, Path],
    format: str = "auto"
) -> List[str]:
    """Load sequences from a file.

    Supports FASTA, plain text (one sequence per line), and tab-delimited formats.

    Args:
        file_path: Path to sequences file
        format: File format - "fasta", "text", "tab", or "auto" (default: "auto")

    Returns:
        List of sequence strings

    Example:
        >>> sequences = load_sequences("sequences.fa")
        >>> len(sequences)
        100
    """
    sequences = []

    with open(file_path) as f:
        current_seq = []

        for line in f:
            line = line.strip()
            if not line or line.startswith('#'):
                continue

            if line.startswith('>'):
                # FASTA header
                if current_seq:
                    sequences.append(''.join(current_seq))
                    current_seq = []

            elif format == "tab" or (format == "auto" and '\t' in line):
                # Tab-delimited format
                parts = line.split('\t')
                if len(parts) >= 2:
                    # Extract sequence from appropriate column
                    if len(parts) == 2:
                        sequences.append(parts[1].upper())
                    else:
                        sequences.append(parts[2].upper())

            else:
                # Plain sequence or FASTA sequence line
                if all(c in 'ACGTNacgtn' for c in line.replace(' ', '')):
                    current_seq.append(line.upper().replace(' ', ''))

        # Add last sequence
        if current_seq:
            sequences.append(''.join(current_seq))

    return sequences


def revcompl(sequence: str) -> str:
    """Generate reverse complement of a DNA sequence.

    Args:
        sequence: DNA sequence string (containing A, C, G, T, N)

    Returns:
        Reverse complement of the input sequence

    Example:
        >>> revcompl('ATCG')
        'CGAT'
        >>> revcompl('ATCGN')
        'NCGAT'
    """
    complement_map = {
        'A': 'T',
        'C': 'G',
        'G': 'C',
        'T': 'A',
        'N': 'N'
    }

    try:
        return ''.join([complement_map[base.upper()] for base in sequence][::-1])
    except KeyError as e:
        raise ValueError(f"Invalid base '{e.args[0]}' in sequence. Only A, C, G, T, N are allowed.")
