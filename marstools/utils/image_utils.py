"""Image manipulation utilities for MARSTools."""

from pathlib import Path
from typing import Union, Optional

try:
    from PIL import Image
    PIL_AVAILABLE = True
except ImportError:
    PIL_AVAILABLE = False


def rotate_image(
    input_path: Union[str, Path],
    output_path: Union[str, Path],
    angle: int = 270,
    expand: bool = True
) -> None:
    """Rotate an image and save to output file.

    Args:
        input_path: Input image file path
        output_path: Output image file path
        angle: Rotation angle in degrees (default: 270)
        expand: Whether to expand output to fit rotated image (default: True)

    Raises:
        ImportError: If PIL/Pillow is not installed
        FileNotFoundError: If input file doesn't exist

    Example:
        >>> rotate_image("plot.png", "plot_rotated.png", angle=90)
    """
    if not PIL_AVAILABLE:
        raise ImportError(
            "Pillow is required for image operations. "
            "Install it with: pip install Pillow"
        )

    input_path = Path(input_path)
    output_path = Path(output_path)

    if not input_path.exists():
        raise FileNotFoundError(f"Input image not found: {input_path}")

    # Open, rotate, and save image
    img = Image.open(input_path)
    rotated = img.rotate(angle, expand=expand)
    rotated.save(output_path)


def resize_image(
    input_path: Union[str, Path],
    output_path: Union[str, Path],
    width: Optional[int] = None,
    height: Optional[int] = None,
    maintain_aspect: bool = True
) -> None:
    """Resize an image and save to output file.

    Args:
        input_path: Input image file path
        output_path: Output image file path
        width: Target width in pixels (optional)
        height: Target height in pixels (optional)
        maintain_aspect: Maintain aspect ratio (default: True)

    Raises:
        ImportError: If PIL/Pillow is not installed
        ValueError: If neither width nor height is specified
        FileNotFoundError: If input file doesn't exist

    Example:
        >>> resize_image("plot.png", "plot_small.png", width=800)
    """
    if not PIL_AVAILABLE:
        raise ImportError(
            "Pillow is required for image operations. "
            "Install it with: pip install Pillow"
        )

    if width is None and height is None:
        raise ValueError("Must specify at least width or height")

    input_path = Path(input_path)
    output_path = Path(output_path)

    if not input_path.exists():
        raise FileNotFoundError(f"Input image not found: {input_path}")

    # Open image
    img = Image.open(input_path)
    original_width, original_height = img.size

    # Calculate new dimensions
    if maintain_aspect:
        if width and height:
            # Both specified, use the one that maintains aspect better
            ratio = min(width / original_width, height / original_height)
            new_width = int(original_width * ratio)
            new_height = int(original_height * ratio)
        elif width:
            ratio = width / original_width
            new_width = width
            new_height = int(original_height * ratio)
        else:  # height
            ratio = height / original_height
            new_width = int(original_width * ratio)
            new_height = height
    else:
        new_width = width or original_width
        new_height = height or original_height

    # Resize and save
    resized = img.resize((new_width, new_height), Image.Resampling.LANCZOS)
    resized.save(output_path)


def convert_format(
    input_path: Union[str, Path],
    output_path: Union[str, Path]
) -> None:
    """Convert image from one format to another.

    Format is determined by file extension.

    Args:
        input_path: Input image file path
        output_path: Output image file path

    Raises:
        ImportError: If PIL/Pillow is not installed
        FileNotFoundError: If input file doesn't exist

    Example:
        >>> convert_format("plot.png", "plot.eps")
        >>> convert_format("plot.jpg", "plot.png")
    """
    if not PIL_AVAILABLE:
        raise ImportError(
            "Pillow is required for image operations. "
            "Install it with: pip install Pillow"
        )

    input_path = Path(input_path)
    output_path = Path(output_path)

    if not input_path.exists():
        raise FileNotFoundError(f"Input image not found: {input_path}")

    # Open and save in new format
    img = Image.open(input_path)
    img.save(output_path)
