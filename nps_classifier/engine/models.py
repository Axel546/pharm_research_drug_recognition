"""
engine.models — pure-Python data models for classification results.

Defines dataclasses used throughout the engine to represent match
outcomes, scoring results, and classification metadata. These are
plain Python dataclasses — not Django ORM models.
"""

from dataclasses import dataclass, field


@dataclass
class MatchResult:
    """Result of matching a molecule against an NPS structural class."""

    class_name: str
    matched: bool
    matched_patterns: list
    excluded: bool = False
    exclusion_reason: str = ""
    similarity_score: float = 0.0
    closest_reference: str = ""
    reference_scores: list = field(default_factory=list)
    highlighted_atoms: list = field(default_factory=list)
    ring_substituents: list = field(default_factory=list)
    rejection_reasons: list[str] = field(default_factory=list)
