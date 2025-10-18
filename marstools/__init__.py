"""MARSTools - Motif Assessment and Ranking Suite.

A comprehensive Python package for motif discovery, assessment, and ranking.
"""

# Import version info first
from .__version__ import (
    __version__,
    __author__,
    __author_email__,
    __description__,
    __url__,
    __license__
)

# Import main modules
from .config import MARSConfig, ScoringConfig, AssessmentConfig
from .core.pwm import PWM
from .scoring.base import MotifScorer
from .scoring.occupancy import MaxOccupancyScorer, SumOccupancyScorer
from .scoring.logodd import MaxLogOddsScorer, SumLogOddsScorer
from .scoring.energy import EnergyScorer
from .assessment import AssessmentResults, MotifAssessment
from .logger import setup_logging, get_logger

__all__ = [
    # Version info
    '__version__',
    '__author__',
    # Configuration
    'MARSConfig',
    'ScoringConfig',
    'AssessmentConfig',
    # Core classes
    'PWM',
    # Scoring
    'MotifScorer',
    'MaxOccupancyScorer',
    'SumOccupancyScorer',
    'MaxLogOddsScorer',
    'SumLogOddsScorer',
    'EnergyScorer',
    # Assessment
    'AssessmentResults',
    'MotifAssessment',
    # Logging
    'setup_logging',
    'get_logger',
]
