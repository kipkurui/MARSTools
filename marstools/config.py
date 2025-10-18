"""Configuration management for MARSTools using dataclasses."""

import os
from dataclasses import dataclass, field
from pathlib import Path
from typing import List, Optional, Dict, Any
import yaml

from .exceptions import ConfigurationError


@dataclass
class ScoringConfig:
    """Configuration for motif scoring."""

    method: str = "maxoccupancyscore"
    background_prob: float = 0.25
    cutoff: int = 500
    use_reverse_complement: bool = True

    def validate(self) -> None:
        """Validate configuration values."""
        if self.background_prob <= 0 or self.background_prob >= 1:
            raise ConfigurationError(
                f"background_prob must be between 0 and 1, got {self.background_prob}"
            )
        if self.cutoff < 0:
            raise ConfigurationError(f"cutoff must be positive, got {self.cutoff}")


@dataclass
class AssessmentConfig:
    """Configuration for motif assessment."""

    metrics: List[str] = field(default_factory=lambda: ["auc", "mncp", "spearman", "pearson"])
    generate_plots: bool = True
    plot_format: str = "png"
    random_seed: int = 10
    max_chip_seq_files: int = 10
    figure_dpi: int = 300

    def validate(self) -> None:
        """Validate configuration values."""
        valid_metrics = {"auc", "mncp", "spearman", "pearson"}
        invalid = set(self.metrics) - valid_metrics
        if invalid:
            raise ConfigurationError(
                f"Invalid metrics: {invalid}. Valid options: {valid_metrics}"
            )

        valid_formats = {"png", "eps", "pdf", "svg"}
        if self.plot_format not in valid_formats:
            raise ConfigurationError(
                f"Invalid plot format: {self.plot_format}. Valid options: {valid_formats}"
            )


@dataclass
class ToolConfig:
    """Configuration for external tool wrappers."""

    timeout: int = 600  # seconds
    capture_output: bool = True
    check_returncode: bool = True


@dataclass
class MARSConfig:
    """Main configuration for MARSTools."""

    # Paths
    meme_path: Optional[str] = None
    output_dir: Path = Path("./results")
    temp_dir: Path = Path("./tmp")
    log_file: Optional[Path] = None

    # Execution
    n_jobs: int = 1
    verbose: int = 0

    # Sub-configurations
    scoring: ScoringConfig = field(default_factory=ScoringConfig)
    assessment: AssessmentConfig = field(default_factory=AssessmentConfig)
    tool: ToolConfig = field(default_factory=ToolConfig)

    def __post_init__(self):
        """Post-initialization processing."""
        # Convert strings to Path objects
        if isinstance(self.output_dir, str):
            self.output_dir = Path(self.output_dir)
        if isinstance(self.temp_dir, str):
            self.temp_dir = Path(self.temp_dir)
        if self.log_file and isinstance(self.log_file, str):
            self.log_file = Path(self.log_file)

        # Set MEME path from environment if not specified
        if self.meme_path is None:
            self.meme_path = os.environ.get('MEME_BIN_PATH', '/usr/local/bin')

        # Create directories
        self.output_dir.mkdir(parents=True, exist_ok=True)
        self.temp_dir.mkdir(parents=True, exist_ok=True)

    def validate(self) -> None:
        """Validate all configuration values."""
        self.scoring.validate()
        self.assessment.validate()

        if self.n_jobs < 1:
            raise ConfigurationError(f"n_jobs must be positive, got {self.n_jobs}")

    @classmethod
    def from_yaml(cls, yaml_path: Path) -> 'MARSConfig':
        """Load configuration from YAML file.

        Args:
            yaml_path: Path to YAML configuration file

        Returns:
            MARSConfig instance

        Raises:
            ConfigurationError: If file cannot be loaded or parsed
        """
        try:
            with open(yaml_path) as f:
                data = yaml.safe_load(f)

            # Handle nested configurations
            if 'scoring' in data:
                data['scoring'] = ScoringConfig(**data['scoring'])
            if 'assessment' in data:
                data['assessment'] = AssessmentConfig(**data['assessment'])
            if 'tool' in data:
                data['tool'] = ToolConfig(**data['tool'])

            return cls(**data)
        except FileNotFoundError:
            raise ConfigurationError(f"Configuration file not found: {yaml_path}")
        except yaml.YAMLError as e:
            raise ConfigurationError(f"Error parsing YAML file: {e}")
        except TypeError as e:
            raise ConfigurationError(f"Invalid configuration format: {e}")

    def to_yaml(self, yaml_path: Path) -> None:
        """Save configuration to YAML file.

        Args:
            yaml_path: Path to save YAML configuration
        """
        # Convert dataclasses to dicts
        data = {
            'meme_path': self.meme_path,
            'output_dir': str(self.output_dir),
            'temp_dir': str(self.temp_dir),
            'log_file': str(self.log_file) if self.log_file else None,
            'n_jobs': self.n_jobs,
            'verbose': self.verbose,
            'scoring': {
                'method': self.scoring.method,
                'background_prob': self.scoring.background_prob,
                'cutoff': self.scoring.cutoff,
                'use_reverse_complement': self.scoring.use_reverse_complement
            },
            'assessment': {
                'metrics': self.assessment.metrics,
                'generate_plots': self.assessment.generate_plots,
                'plot_format': self.assessment.plot_format,
                'random_seed': self.assessment.random_seed,
                'max_chip_seq_files': self.assessment.max_chip_seq_files,
                'figure_dpi': self.assessment.figure_dpi
            },
            'tool': {
                'timeout': self.tool.timeout,
                'capture_output': self.tool.capture_output,
                'check_returncode': self.tool.check_returncode
            }
        }

        with open(yaml_path, 'w') as f:
            yaml.dump(data, f, default_flow_style=False, sort_keys=False)


# Global configuration instance
_config: Optional[MARSConfig] = None


def get_config() -> MARSConfig:
    """Get the global configuration instance.

    Returns:
        Global MARSConfig instance
    """
    global _config
    if _config is None:
        _config = MARSConfig()
    return _config


def set_config(config: MARSConfig) -> None:
    """Set the global configuration instance.

    Args:
        config: MARSConfig instance to set as global
    """
    global _config
    config.validate()
    _config = config
