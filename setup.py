"""Setup script for MARSTools package."""

from setuptools import setup, find_packages
from pathlib import Path

# Read version
version_file = Path(__file__).parent / "marstools" / "__version__.py"
version_info = {}
exec(version_file.read_text(), version_info)

# Read README
readme = Path(__file__).parent / "README.md"
long_description = readme.read_text() if readme.exists() else ""

setup(
    name="marstools",
    version=version_info['__version__'],
    author=version_info['__author__'],
    author_email=version_info['__author_email__'],
    description=version_info['__description__'],
    long_description=long_description,
    long_description_content_type="text/markdown",
    url=version_info['__url__'],
    license=version_info['__license__'],

    # Package discovery
    packages=find_packages(exclude=["tests", "tests.*", "examples"]),

    # Python version requirement
    python_requires=">=3.7",

    # Dependencies
    install_requires=[
        "click>=8.0.0",
        "numpy>=1.21.0,<2.0.0",
        "pandas>=1.3.0,<3.0.0",
        "scipy>=1.7.0,<2.0.0",
        "scikit-learn>=1.0.0,<2.0.0",
        "matplotlib>=3.5.0,<4.0.0",
        "seaborn>=0.12.0,<1.0.0",
        "Pillow>=9.0.0,<11.0.0",
        "pyyaml>=6.0",
    ],

    # Optional dependencies
    extras_require={
        "dev": [
            "pytest>=7.0.0",
            "pytest-cov>=3.0.0",
            "black>=22.0.0",
            "flake8>=4.0.0",
            "mypy>=0.950",
            "isort>=5.10.0",
        ],
        "docs": [
            "sphinx>=4.0.0",
            "sphinx-rtd-theme>=1.0.0",
            "sphinx-click>=3.0.0",
        ],
        "bio": [
            "pybedtools>=0.9.0",
            "gimmemotifs>=0.18.0",
        ],
    },

    # Entry points for CLI
    entry_points={
        "console_scripts": [
            "mars=marstools.cli:main",
        ],
    },

    # Classifiers
    classifiers=[
        "Development Status :: 4 - Beta",
        "Intended Audience :: Science/Research",
        "Topic :: Scientific/Engineering :: Bio-Informatics",
        "License :: OSI Approved :: MIT License",
        "Programming Language :: Python :: 3",
        "Programming Language :: Python :: 3.7",
        "Programming Language :: Python :: 3.8",
        "Programming Language :: Python :: 3.9",
        "Programming Language :: Python :: 3.10",
        "Programming Language :: Python :: 3.11",
    ],

    # Keywords
    keywords="bioinformatics motif genomics chip-seq",

    # Project URLs
    project_urls={
        "Bug Reports": "https://github.com/kipkurui/MARSTools/issues",
        "Source": "https://github.com/kipkurui/MARSTools",
        "Documentation": "https://github.com/kipkurui/MARSTools/blob/master/README.md",
    },
)
