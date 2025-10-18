# MARSTools

**Motif Assessment and Ranking Suite** - A modern Python toolkit for motif discovery, assessment, and ranking.

MARSTools provides a comprehensive suite of tools for analyzing transcription factor binding motifs using ChIP-seq data. The package has been completely modernized with:

- **Professional CLI** using Click
- **Object-Oriented Design** with full type hints
- **Multiple Scoring Methods** (MaxOccupancy, SumOccupancy, LogOdds, Energy)
- **Assessment Metrics** (AUC, MNCP, Spearman, Pearson)
- **Modern Python 3.7+** with proper packaging
- **External Tool Wrappers** for MEME Suite, GimmeMotifs, FISim

## Features

### Scoring Methods
- **MaxOccupancyScorer** - Maximum occupancy score across sequence
- **SumOccupancyScorer** - Sum of occupancy scores
- **MaxLogOddsScorer** - Maximum log-odds score
- **SumLogOddsScorer** - Sum of log-odds scores
- **EnergyScorer** - Energy-based scoring (BEEML)

### Assessment Metrics
- **AUC** - Area Under ROC Curve
- **MNCP** - Mean Normalized Conditional Probability
- **Spearman** - Spearman rank correlation
- **Pearson** - Pearson correlation

### External Tools
- **FISim** - Motif similarity comparison
- **CentriMo** - Enrichment analysis (coming soon)
- **GimmeMotifs** - ROC analysis (coming soon)
- **TOMTOM** - Motif comparison (coming soon)

## Installation

### Using Conda (Recommended)

```bash
# Clone the repository
git clone https://github.com/kipkurui/MARSTools
cd MARSTools

# Create conda environment with all dependencies
conda env create -f environment.yml

# Activate the environment
conda activate marstools

# Install MARSTools in development mode
pip install -e .

# Verify installation
mars --version
```

### Using pip

```bash
# Clone and install
git clone https://github.com/kipkurui/MARSTools
cd MARSTools
pip install -e .

# Or install directly from GitHub
pip install git+https://github.com/kipkurui/MARSTools.git
```

## Quick Start

### Command Line Interface

```bash
# Get help
mars --help

# Score sequences using a motif
mars score motifs.meme sequences.txt --method maxocc

# Assess motif quality against ChIP-seq data
mars assess motifs.meme chipseq_peaks.txt --method maxlogodd --output results.txt

# Run FISim motif comparison
mars fisim motifs.meme --output comparison.fisim

# Use verbose logging
mars -vv assess motifs.meme chipseq_peaks.txt

# Generate configuration file
mars init-config --output mars_config.yaml
```

### Python API

```python
from marstools import (
    PWM,
    MaxOccupancyScorer,
    ScoringConfig,
    MotifAssessment
)

# Load motif from MEME file
pwm = PWM.from_meme_file("motifs.meme", "CTCF")

# Create scorer
config = ScoringConfig(background_prob=0.25, use_reverse_complement=True)
scorer = MaxOccupancyScorer(pwm, config)

# Score sequences
sequences = ["ACGTACGT", "TTAAGGCC", "GGCCAATT"]
scores = scorer.score_sequences(sequences)
print(scores)

# Run assessment on ChIP-seq data
assessment = MotifAssessment(scorer, motif_name="CTCF")
results = assessment.assess_file("chipseq_peaks.txt")

print(f"AUC: {results.auc:.4f}")
print(f"MNCP: {results.mncp:.4f}")
print(f"Spearman: {results.spearman:.4f}")
print(f"Pearson: {results.pearson:.4f}")
```

## Requirements

- **Python 3.7+** (Python 2 is no longer supported)
- **MEME Suite** (>=5.4.0) - [Download](http://meme-suite.org/doc/download.html)
- **GimmeMotifs** (>=0.18.0) - Optional, for motif discovery
- **FISim** - Included in package

## Documentation

### Available Commands

Run `mars --help` or `mars <command> --help` for detailed help:

```bash
mars score       # Score sequences with a motif
mars assess      # Assess motif quality using ChIP-seq data
mars fisim       # Run FISim motif comparison
mars init-config # Generate configuration file
```

### Configuration

Create a custom configuration file:

```bash
mars init-config --output my_config.yaml
```

Edit the YAML file and use it:

```bash
mars --config my_config.yaml assess motifs.meme chipseq.txt
```

### Examples

See the `examples/` directory for complete usage examples:

```bash
# Run basic usage example
python examples/basic_usage.py
```

## Testing

```bash
# Run all tests
pytest tests/ -v

# Run with coverage
pytest --cov=marstools --cov-report=html

# Run specific test file
pytest tests/test_scoring.py -v
```

## Architecture

The package follows modern Python best practices:

- **Type Hints** - Full type annotations throughout
- **Dataclasses** - For configuration management
- **Abstract Base Classes** - For extensibility
- **Logging** - Proper logging instead of print statements
- **Subprocess** - Secure command execution
- **Click CLI** - Professional command-line interface

## Migration from Old Scripts

The old Python 2 scripts (`run_fisim.py`, `run_centrimo.py`, etc.) still work for backward compatibility. However, we recommend migrating to the new CLI:

### Old Way
```bash
python run_fisim.py motif_name motifs.meme results/
python Assess_by_score.py CTCF maxoccupancyscore motifs.meme chipseq_list.txt results/
```

### New Way
```bash
mars fisim motifs.meme --output results/comparison.fisim
mars assess motifs.meme chipseq_peaks.txt --method maxocc --output results/assessment.txt
```

## Contributing

Contributions are welcome! Please feel free to submit a Pull Request.

## Citation

If you use MARSTools in your research, please cite:

[Add citation information here]

## License

MIT License - see LICENSE file for details.

## Support

- **Issues**: [GitHub Issues](https://github.com/kipkurui/MARSTools/issues)
- **Documentation**: [GitHub Wiki](https://github.com/kipkurui/MARSTools/wiki)
- **Source**: [GitHub Repository](https://github.com/kipkurui/MARSTools)
