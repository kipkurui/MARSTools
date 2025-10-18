"""
Basic usage examples for MARSTools.

This script demonstrates the core functionality of the new MARSTools API.
"""

from pathlib import Path
from marstools import (
    PWM,
    MaxOccupancyScorer,
    SumOccupancyScorer,
    ScoringConfig,
    MARSConfig,
    setup_logging,
)

# Setup logging
setup_logging(verbose=1)  # INFO level

def example1_basic_scoring():
    """Example 1: Basic motif scoring from MEME file."""
    print("\n" + "="*60)
    print("Example 1: Basic Motif Scoring")
    print("="*60)

    # Create a simple test PWM
    test_pwm = PWM(
        matrix={
            "A": [0.25, 0.75, 0.0, 0.0],
            "C": [0.25, 0.0, 0.75, 0.0],
            "G": [0.25, 0.0, 0.0, 0.75],
            "T": [0.25, 0.25, 0.25, 0.25]
        },
        name="TestMotif"
    )

    # Create scorer
    config = ScoringConfig(method="maxoccupancyscore")
    scorer = MaxOccupancyScorer(test_pwm, config)

    # Score some sequences
    sequences = [
        "ACGTACGTACGT",
        "AACCGGTTAATT",
        "TTTTAAAACCCC"
    ]

    print(f"\nScoring {len(sequences)} sequences with {scorer}")
    scores = scorer.score_sequences(sequences)

    print("\nResults:")
    for seq, score in zip(sequences, scores):
        print(f"  {seq}: {score:.6f}")


def example2_from_meme_file():
    """Example 2: Load PWM from MEME file and score sequences."""
    print("\n" + "="*60)
    print("Example 2: Loading from MEME File")
    print("="*60)

    # This would load from an actual MEME file
    # meme_file = Path("path/to/your/motifs.meme")
    #
    # scorer = MaxOccupancyScorer.from_meme_file(
    #     meme_file,
    #     motif_name="CTCF",
    #     config=ScoringConfig()
    # )
    #
    # sequences = ["ACGTACGT", "TTAAGGCC"]
    # scores = scorer.score_sequences(sequences)

    print("To use this example:")
    print("1. Provide a MEME format file")
    print("2. Specify the motif name")
    print("3. Score your sequences")
    print("\nSee example1 for a working demo with test data")


def example3_custom_configuration():
    """Example 3: Using custom configuration."""
    print("\n" + "="*60)
    print("Example 3: Custom Configuration")
    print("="*60)

    # Create custom scoring configuration
    config = ScoringConfig(
        method="maxoccupancyscore",
        background_prob=0.25,
        cutoff=1000,
        use_reverse_complement=True
    )

    # Create test PWM
    test_pwm = PWM(
        matrix={
            "A": [0.9, 0.1, 0.1, 0.1],
            "C": [0.05, 0.8, 0.05, 0.05],
            "G": [0.025, 0.05, 0.8, 0.05],
            "T": [0.025, 0.05, 0.05, 0.8]
        },
        name="CustomMotif"
    )

    scorer = MaxOccupancyScorer(test_pwm, config)

    print(f"Created scorer with custom config:")
    print(f"  - Background probability: {config.background_prob}")
    print(f"  - Cutoff: {config.cutoff}")
    print(f"  - Use reverse complement: {config.use_reverse_complement}")

    # Test with reverse complement
    seq = "ACGT"
    score_forward = scorer.score_sequence(seq)
    print(f"\nScoring '{seq}':")
    print(f"  Score: {score_forward:.6f}")


def example4_compare_methods():
    """Example 4: Compare different scoring methods."""
    print("\n" + "="*60)
    print("Example 4: Comparing Scoring Methods")
    print("="*60)

    # Create test PWM
    test_pwm = PWM(
        matrix={
            "A": [0.8, 0.1, 0.1, 0.1],
            "C": [0.1, 0.8, 0.1, 0.1],
            "G": [0.05, 0.05, 0.7, 0.1],
            "T": [0.05, 0.05, 0.1, 0.7]
        },
        name="CompareMotif"
    )

    config = ScoringConfig()

    # Create different scorers
    max_scorer = MaxOccupancyScorer(test_pwm, config)
    sum_scorer = SumOccupancyScorer(test_pwm, config)

    # Test sequences
    sequences = [
        "ACGTACGTACGT",
        "AAAACCCCGGGGTTTT",
        "TTTTGGGGCCCCAAAA"
    ]

    print("\nComparing MaxOccupancy vs SumOccupancy:")
    print(f"{'Sequence':<20} {'MaxOcc':<12} {'SumOcc':<12}")
    print("-" * 44)

    for seq in sequences:
        max_score = max_scorer.score_sequence(seq)
        sum_score = sum_scorer.score_sequence(seq)
        print(f"{seq:<20} {max_score:>11.6f} {sum_score:>11.6f}")


def example5_global_config():
    """Example 5: Using global configuration."""
    print("\n" + "="*60)
    print("Example 5: Global Configuration")
    print("="*60)

    # Create and configure global settings
    config = MARSConfig(
        output_dir=Path("./my_results"),
        temp_dir=Path("./my_tmp"),
        verbose=2,
        n_jobs=4
    )

    print("Global configuration:")
    print(f"  Output directory: {config.output_dir}")
    print(f"  Temp directory: {config.temp_dir}")
    print(f"  Verbosity: {config.verbose}")
    print(f"  Number of jobs: {config.n_jobs}")

    # This configuration can be saved
    # config.to_yaml(Path("mars_config.yaml"))

    # And loaded later
    # config = MARSConfig.from_yaml(Path("mars_config.yaml"))


if __name__ == '__main__':
    print("\n" + "="*60)
    print("MARSTools - Basic Usage Examples")
    print("="*60)

    # Run all examples
    example1_basic_scoring()
    example2_from_meme_file()
    example3_custom_configuration()
    example4_compare_methods()
    example5_global_config()

    print("\n" + "="*60)
    print("Examples completed!")
    print("="*60)
    print("\nFor more advanced usage, see the documentation.")
    print("For CLI usage, run: mars --help")
