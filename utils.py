import os
import errno
from PIL import Image
from distutils.spawn import find_executable

# Try to find MEME path dynamically, fall back to environment variable
try:
    meme_path = "/%s" % find_executable('meme').strip("meme")
except (AttributeError, TypeError):
    # Check environment variable first, then use a sensible default
    meme_path = os.environ.get('MEME_BIN_PATH', '/usr/local/bin')
    if not os.path.exists(meme_path):
        print(f"Warning: MEME path not found at {meme_path}. Please set MEME_BIN_PATH environment variable.")


BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def mkdir_p(path):
    """
    Create directory with parents, similar to mkdir -p command.
    Doesn't raise error if directory already exists.

    Args:
        path: Directory path to create
    """
    try:
        os.makedirs(path)
    except OSError as exc:
        if exc.errno == errno.EEXIST and os.path.isdir(path):
            pass
        else:
            raise


def tab2fasta(posneg, fasta, background, cutoff=500):
    """
    Convert tab-delimited file to FASTA format, splitting into foreground and background.

    Args:
        posneg: Input tab-delimited file path
        fasta: Output FASTA file for foreground sequences (first 'cutoff' sequences)
        background: Output FASTA file for background sequences (remaining sequences)
        cutoff: Number of sequences to write to foreground file (default: 500)
    """
    i = 0
    with open(posneg) as tab:
        with open(fasta, 'w') as fa:
            with open(background, 'w') as bg:
                for line in tab:
                    details = line.split()
                    if len(details) == 2:
                        pos = 1
                    else:
                        pos = 2
                    if i < cutoff:
                        fa.write(">" + line.split()[0] + '\n' + line.split()[pos] + "\n")
                    else:
                        bg.write(">" + line.split()[0] + '\n' + line.split()[pos] + "\n")
                    i += 1


def rotate_image(figure_in, figure_out):
    """
    Rotate an image 270 degrees and save to output file.

    Args:
        figure_in: Input image file path
        figure_out: Output image file path
    """
    src_im = Image.open(figure_in)
    im = src_im.rotate(270, expand=True)
    im.save(figure_out)


def revcompl(sequence):
    """
    Generate reverse complement of a DNA sequence.

    Args:
        sequence: DNA sequence string (containing A, C, G, T)

    Returns:
        Reverse complement of the input sequence

    Example:
        >>> revcompl('ATCG')
        'CGAT'
    """
    complement_map = {'A': 'T', 'C': 'G', 'G': 'C', 'T': 'A'}
    return ''.join([complement_map[base] for base in sequence][::-1])