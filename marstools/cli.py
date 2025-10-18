"""Command-line interface for MARSTools using Click."""

import click
from pathlib import Path
import sys

from .__version__ import __version__
from .config import MARSConfig, get_config, set_config
from .logger import setup_logging, get_logger
from .scoring.occupancy import MaxOccupancyScorer, SumOccupancyScorer
from .scoring.logodd import MaxLogOddsScorer, SumLogOddsScorer
from .scoring.energy import EnergyScorer
from .assessment import MotifAssessment
from .tools.fisim import FISim
from .tools.centrimo import CentriMo
from .tools.gimme import GimmeMotifs
from .exceptions import MARSToolsError

logger = get_logger('cli')


@click.group()
@click.version_option(version=__version__, prog_name="MARSTools")
@click.option(
    '--verbose', '-v',
    count=True,
    help='Increase verbosity (can be repeated: -v, -vv)'
)
@click.option(
    '--config', '-c',
    type=click.Path(exists=True, path_type=Path),
    help='Path to configuration YAML file'
)
@click.option(
    '--output-dir', '-o',
    type=click.Path(path_type=Path),
    help='Output directory for results'
)
@click.pass_context
def mars(ctx, verbose, config, output_dir):
    """MARS - Motif Assessment and Ranking Suite

    A comprehensive toolkit for motif discovery, assessment, and ranking.

    \b
    Examples:
        # Score motifs with default settings
        mars score motifs.meme sequences.txt

        # Run with verbose logging
        mars -vv score motifs.meme sequences.txt

        # Use custom configuration
        mars --config mars.yaml score motifs.meme sequences.txt
    """
    # Ensure context exists
    ctx.ensure_object(dict)

    # Setup logging
    setup_logging(verbose=verbose)

    # Load or create configuration
    if config:
        try:
            cfg = MARSConfig.from_yaml(config)
            logger.info(f"Loaded configuration from {config}")
        except Exception as e:
            logger.error(f"Failed to load configuration: {e}")
            sys.exit(1)
    else:
        cfg = MARSConfig()

    # Override output directory if specified
    if output_dir:
        cfg.output_dir = output_dir

    cfg.verbose = verbose
    set_config(cfg)
    ctx.obj['config'] = cfg

    logger.info(f"MARSTools v{__version__}")
    logger.debug(f"Configuration: {cfg}")


@mars.command()
@click.argument('motif_file', type=click.Path(exists=True, path_type=Path))
@click.argument('sequences_file', type=click.Path(exists=True, path_type=Path))
@click.option(
    '--method', '-m',
    type=click.Choice(['maxocc', 'sumocc', 'maxlogodd', 'sumlogodd', 'energy'], case_sensitive=False),
    default='maxocc',
    help='Scoring method to use'
)
@click.option(
    '--motif-name',
    default='MOTIF',
    help='Name of motif to extract from MEME file'
)
@click.option(
    '--output', '-o',
    type=click.Path(path_type=Path),
    help='Output file for scores'
)
@click.pass_context
def score(ctx, motif_file, sequences_file, method, motif_name, output):
    """Score sequences using a motif PWM.

    \b
    MOTIF_FILE: Path to MEME format motif file
    SEQUENCES_FILE: Path to file with sequences (one per line or FASTA)

    \b
    Examples:
        mars score motifs.meme sequences.txt
        mars score motifs.meme sequences.txt --method sumocc
        mars score motifs.meme sequences.txt --output scores.txt
    """
    try:
        config = ctx.obj['config']

        # Select scorer based on method
        scorer_map = {
            'maxocc': MaxOccupancyScorer,
            'sumocc': SumOccupancyScorer,
            'maxlogodd': MaxLogOddsScorer,
            'sumlogodd': SumLogOddsScorer,
            'energy': EnergyScorer
        }
        scorer_class = scorer_map[method.lower()]

        logger.info(f"Loading motif '{motif_name}' from {motif_file}")
        scorer = scorer_class.from_meme_file(
            motif_file,
            motif_name=motif_name,
            config=config.scoring
        )

        logger.info(f"Loading sequences from {sequences_file}")
        sequences = _load_sequences(sequences_file)
        logger.info(f"Loaded {len(sequences)} sequences")

        logger.info(f"Scoring sequences with {method}")
        scores = scorer.score_sequences(sequences)

        # Output results
        if output:
            output.parent.mkdir(parents=True, exist_ok=True)
            with open(output, 'w') as f:
                for seq, score_val in zip(sequences, scores):
                    f.write(f"{seq[:50]}...\t{score_val:.6f}\n")
            logger.info(f"Scores written to {output}")
            click.echo(f"Scores written to {output}")
        else:
            click.echo("\nSequence\tScore")
            click.echo("-" * 50)
            for seq, score_val in zip(sequences[:10], scores[:10]):
                seq_display = seq[:40] + "..." if len(seq) > 40 else seq
                click.echo(f"{seq_display}\t{score_val:.6f}")
            if len(sequences) > 10:
                click.echo(f"... and {len(sequences) - 10} more sequences")

        click.echo(f"\nStatistics:")
        click.echo(f"  Mean score: {sum(scores)/len(scores):.6f}")
        click.echo(f"  Max score:  {max(scores):.6f}")
        click.echo(f"  Min score:  {min(scores):.6f}")

    except MARSToolsError as e:
        logger.error(f"Error: {e}")
        click.echo(f"Error: {e}", err=True)
        sys.exit(1)
    except Exception as e:
        logger.exception(f"Unexpected error: {e}")
        click.echo(f"Unexpected error: {e}", err=True)
        sys.exit(1)


@mars.command()
@click.option(
    '--output', '-o',
    type=click.Path(path_type=Path),
    default='mars_config.yaml',
    help='Output path for configuration file'
)
def init_config(output):
    """Generate a default configuration file.

    \b
    Example:
        mars init-config
        mars init-config --output my_config.yaml
    """
    try:
        config = MARSConfig()
        config.to_yaml(output)
        click.echo(f"Configuration file created: {output}")
        click.echo("\nEdit this file to customize MARSTools behavior.")
        click.echo("Use with: mars --config {output} <command>")
    except Exception as e:
        click.echo(f"Error creating config: {e}", err=True)
        sys.exit(1)


@mars.command()
@click.argument('motif_file', type=click.Path(exists=True, path_type=Path))
@click.argument('chipseq_file', type=click.Path(exists=True, path_type=Path))
@click.option(
    '--method', '-m',
    type=click.Choice(['maxocc', 'sumocc', 'maxlogodd', 'sumlogodd', 'energy'], case_sensitive=False),
    default='maxocc',
    help='Scoring method to use'
)
@click.option(
    '--motif-name',
    default='MOTIF',
    help='Name of motif to extract from MEME file'
)
@click.option(
    '--output', '-o',
    type=click.Path(path_type=Path),
    help='Output file for assessment results'
)
@click.pass_context
def assess(ctx, motif_file, chipseq_file, method, motif_name, output):
    """Assess motif quality using ChIP-seq data.

    \b
    MOTIF_FILE: Path to MEME format motif file
    CHIPSEQ_FILE: Path to ChIP-seq data file (tab-delimited)

    \b
    ChIP-seq file format:
        - 2 columns: location, sequence
        - 3 columns: location, intensity_score, sequence

    \b
    Examples:
        mars assess motifs.meme chipseq_peaks.txt
        mars assess motifs.meme chipseq_peaks.txt --method maxlogodd
        mars assess motifs.meme chipseq_peaks.txt --output results.txt
    """
    try:
        config = ctx.obj['config']

        # Select scorer based on method
        scorer_map = {
            'maxocc': MaxOccupancyScorer,
            'sumocc': SumOccupancyScorer,
            'maxlogodd': MaxLogOddsScorer,
            'sumlogodd': SumLogOddsScorer,
            'energy': EnergyScorer
        }
        scorer_class = scorer_map[method.lower()]

        logger.info(f"Loading motif '{motif_name}' from {motif_file}")
        scorer = scorer_class.from_meme_file(
            motif_file,
            motif_name=motif_name,
            config=config.scoring
        )

        logger.info(f"Creating assessment with {method} scorer")
        assessment = MotifAssessment(
            scorer=scorer,
            motif_name=motif_name,
            config=config.assessment
        )

        logger.info(f"Running assessment on {chipseq_file}")
        results = assessment.assess_file(chipseq_file)

        # Display results
        click.echo("\n" + "=" * 60)
        click.echo(f"Assessment Results: {results.motif_name}")
        click.echo("=" * 60)
        click.echo(f"Scoring Method:  {results.scoring_method}")
        click.echo(f"Cell Line:       {results.cell_line}")
        click.echo(f"Sequences:       {results.num_sequences}")
        click.echo(f"\nMetrics:")
        click.echo(f"  AUC:           {results.auc:.4f}")
        click.echo(f"  MNCP:          {results.mncp:.4f}")
        click.echo(f"  Spearman:      {results.spearman:.4f}")
        click.echo(f"  Pearson:       {results.pearson:.4f}")
        click.echo("=" * 60)

        # Save to file if requested
        if output:
            assessment.save_results([results], output, include_average=False)
            click.echo(f"\nResults saved to: {output}")

    except MARSToolsError as e:
        logger.error(f"Error: {e}")
        click.echo(f"Error: {e}", err=True)
        sys.exit(1)
    except Exception as e:
        logger.exception(f"Unexpected error: {e}")
        click.echo(f"Unexpected error: {e}", err=True)
        sys.exit(1)


@mars.command()
@click.argument('motif_file', type=click.Path(exists=True, path_type=Path))
@click.option(
    '--output', '-o',
    type=click.Path(path_type=Path),
    required=True,
    help='Output file for FISim results'
)
@click.option(
    '--core/--no-core',
    default=True,
    help='Use core comparison mode (default: True)'
)
@click.option(
    '--id/--no-id',
    default=True,
    help='Include ID in output (default: True)'
)
@click.option(
    '--tool-path',
    type=click.Path(exists=True, path_type=Path),
    help='Path to MARSTools installation directory'
)
def fisim(motif_file, output, core, id, tool_path):
    """Run FISim motif comparison.

    \b
    MOTIF_FILE: Path to MEME format motif file

    \b
    FISim compares motifs and computes similarity scores.

    \b
    Examples:
        mars fisim motifs.meme --output results.fisim
        mars fisim motifs.meme -o results.fisim --no-core
        mars fisim motifs.meme -o results.fisim --tool-path /path/to/MARSTools
    """
    try:
        logger.info(f"Running FISim on {motif_file}")

        # Create FISim wrapper
        fisim_tool = FISim(tool_path=str(tool_path) if tool_path else None)

        # Run FISim
        result = fisim_tool.run(
            motif_file=motif_file,
            output_file=output,
            use_core=core,
            use_id=id
        )

        if result.success:
            click.echo(f"\nFISim completed successfully!")
            click.echo(f"Results written to: {output}")
            if result.stdout:
                click.echo(f"\nOutput:\n{result.stdout}")
        else:
            click.echo(f"\nFISim failed with return code {result.returncode}", err=True)
            if result.stderr:
                click.echo(f"Error: {result.stderr}", err=True)
            sys.exit(1)

    except MARSToolsError as e:
        logger.error(f"Error: {e}")
        click.echo(f"Error: {e}", err=True)
        sys.exit(1)
    except Exception as e:
        logger.exception(f"Unexpected error: {e}")
        click.echo(f"Unexpected error: {e}", err=True)
        sys.exit(1)


@mars.command()
@click.argument('sequences_file', type=click.Path(exists=True, path_type=Path))
@click.argument('motif_file', type=click.Path(exists=True, path_type=Path))
@click.option(
    '--output', '-o',
    type=click.Path(path_type=Path),
    required=True,
    help='Output directory for CentriMo results'
)
@click.option(
    '--background', '-b',
    type=click.Path(exists=True, path_type=Path),
    help='Background sequences file (FASTA format)'
)
@click.option(
    '--local/--no-local',
    default=True,
    help='Use local mode (default: True)'
)
@click.option(
    '--score-threshold',
    type=float,
    default=5.0,
    help='Score threshold (default: 5.0)'
)
@click.option(
    '--evalue-threshold',
    type=float,
    default=100000.0,
    help='E-value threshold (default: 100000.0)'
)
@click.option(
    '--tool-path',
    type=click.Path(exists=True, path_type=Path),
    help='Path to MEME Suite bin directory'
)
def centrimo(sequences_file, motif_file, output, background, local, score_threshold, evalue_threshold, tool_path):
    """Run CentriMo motif enrichment analysis.

    \b
    SEQUENCES_FILE: Path to FASTA format sequences file
    MOTIF_FILE: Path to MEME format motif file

    \b
    CentriMo performs motif enrichment analysis to determine if motifs are
    centrally enriched in sequences.

    \b
    Examples:
        mars centrimo peaks.fa motifs.meme --output results/centrimo
        mars centrimo peaks.fa motifs.meme -o results/ --background background.fa
        mars centrimo peaks.fa motifs.meme -o results/ --tool-path /usr/local/meme/bin
    """
    try:
        logger.info(f"Running CentriMo on {sequences_file}")

        # Create CentriMo wrapper
        centrimo_tool = CentriMo(tool_path=str(tool_path) if tool_path else None)

        # Run CentriMo
        result = centrimo_tool.run(
            sequences_file=sequences_file,
            motif_file=motif_file,
            output_dir=output,
            background_file=background,
            local=local,
            score_threshold=score_threshold,
            evalue_threshold=evalue_threshold
        )

        if result.success:
            click.echo(f"\nCentriMo completed successfully!")
            click.echo(f"Results written to: {output}")

            # Show output files
            if result.output_files:
                click.echo(f"\nOutput files:")
                for name, path in result.output_files.items():
                    click.echo(f"  - {name}: {path}")

            # Parse and show top results if available
            centrimo_txt = result.output_files.get('centrimo_txt')
            if centrimo_txt and centrimo_txt.exists():
                try:
                    results = centrimo_tool.parse_results(centrimo_txt)
                    if results:
                        click.echo(f"\nTop 5 enriched motifs:")
                        for i, res in enumerate(results[:5], 1):
                            click.echo(f"  {i}. {res['motif_id']}: E-value={res['evalue']:.2e}")
                except Exception as e:
                    logger.debug(f"Could not parse results: {e}")

        else:
            click.echo(f"\nCentriMo failed with return code {result.returncode}", err=True)
            if result.stderr:
                click.echo(f"Error: {result.stderr}", err=True)
            sys.exit(1)

    except MARSToolsError as e:
        logger.error(f"Error: {e}")
        click.echo(f"Error: {e}", err=True)
        sys.exit(1)
    except Exception as e:
        logger.exception(f"Unexpected error: {e}")
        click.echo(f"Unexpected error: {e}", err=True)
        sys.exit(1)


@mars.command()
@click.argument('motif_file', type=click.Path(exists=True, path_type=Path))
@click.argument('sequences_file', type=click.Path(exists=True, path_type=Path))
@click.argument('background_file', type=click.Path(exists=True, path_type=Path))
@click.option(
    '--output', '-o',
    type=click.Path(path_type=Path),
    help='Output file for metrics (default: print to stdout)'
)
@click.option(
    '--tool-path',
    type=click.Path(exists=True, path_type=Path),
    help='Path to GimmeMotifs installation'
)
def gimme(motif_file, sequences_file, background_file, output, tool_path):
    """Run GimmeMotifs ROC analysis.

    \b
    MOTIF_FILE: Path to MEME format motif file
    SEQUENCES_FILE: Path to FASTA sequences file
    BACKGROUND_FILE: Path to FASTA background sequences file

    \b
    GimmeMotifs performs motif performance assessment using ROC analysis.
    Metrics include: ROC AUC, MNCP, Enrichment at 5% FDR, Max Enrichment,
    and Recall at 10% FDR.

    \b
    Examples:
        mars gimme motifs.meme peaks.fa background.fa
        mars gimme motifs.meme peaks.fa bg.fa --output metrics.txt
        mars gimme motifs.meme peaks.fa bg.fa --tool-path /usr/local/bin
    """
    try:
        logger.info(f"Running GimmeMotifs ROC on {motif_file}")

        # Create GimmeMotifs wrapper
        gimme_tool = GimmeMotifs(tool_path=str(tool_path) if tool_path else None)

        # Run GimmeMotifs ROC
        result = gimme_tool.run_roc(
            motif_file=motif_file,
            sequences_file=sequences_file,
            background_file=background_file,
            output_file=output
        )

        if result.success:
            click.echo(f"\nGimmeMotifs ROC completed successfully!")

            # Parse and display results
            try:
                metrics = gimme_tool.parse_roc_output(result.stdout)

                if metrics:
                    click.echo(f"\nMotif Performance Metrics:")
                    click.echo("-" * 80)
                    click.echo(f"{'Motif':<20} {'ROC AUC':>10} {'MNCP':>10} {'Enr@5%FDR':>12} {'MaxEnr':>10} {'Recall@10%':>12}")
                    click.echo("-" * 80)

                    for m in metrics:
                        click.echo(
                            f"{m['motif']:<20} "
                            f"{m['roc_auc']:>10.4f} "
                            f"{m['mncp']:>10.4f} "
                            f"{m['enr_at_5_fdr']:>12.4f} "
                            f"{m['max_enr']:>10.4f} "
                            f"{m['recall_at_10_fdr']:>12.4f}"
                        )

                    if output:
                        click.echo(f"\nResults saved to: {output}")
                else:
                    # Just print raw output if parsing failed
                    click.echo(f"\n{result.stdout}")

            except Exception as e:
                logger.debug(f"Could not parse results: {e}")
                click.echo(f"\n{result.stdout}")

        else:
            click.echo(f"\nGimmeMotifs failed with return code {result.returncode}", err=True)
            if result.stderr:
                click.echo(f"Error: {result.stderr}", err=True)
            sys.exit(1)

    except MARSToolsError as e:
        logger.error(f"Error: {e}")
        click.echo(f"Error: {e}", err=True)
        sys.exit(1)
    except Exception as e:
        logger.exception(f"Unexpected error: {e}")
        click.echo(f"Unexpected error: {e}", err=True)
        sys.exit(1)


def _load_sequences(sequences_file: Path) -> list:
    """Load sequences from file (plain text or FASTA).

    Args:
        sequences_file: Path to sequences file

    Returns:
        List of sequence strings
    """
    sequences = []

    with open(sequences_file) as f:
        current_seq = []
        for line in f:
            line = line.strip()
            if not line:
                continue

            if line.startswith('>'):
                # FASTA header
                if current_seq:
                    sequences.append(''.join(current_seq))
                    current_seq = []
            elif line.startswith('#'):
                # Comment
                continue
            else:
                # Check if this looks like a sequence
                if all(c in 'ACGTNacgtn' for c in line.replace(' ', '')):
                    current_seq.append(line.upper().replace(' ', ''))
                else:
                    # Might be tab-delimited with sequence in a column
                    parts = line.split('\t')
                    if len(parts) >= 2:
                        current_seq.append(parts[1].upper())

        # Add last sequence
        if current_seq:
            sequences.append(''.join(current_seq))

    return sequences


def main():
    """Entry point for the CLI."""
    mars(obj={})


if __name__ == '__main__':
    main()
