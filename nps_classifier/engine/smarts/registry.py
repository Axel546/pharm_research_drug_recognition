"""
engine.smarts.registry — central registry of all SMARTS pattern sets.

Provides a unified lookup mechanism that maps NPS class names to their
corresponding SMARTS pattern modules, enabling dynamic pattern discovery
and registration.

Adding a new drug class requires only two steps:
    1. Create a new module in engine/smarts/ with get_patterns() and
       get_exclusions() functions (following the phenethylamines template).
    2. Add one line to _REGISTRY below.
"""

from __future__ import annotations

from typing import Any

from engine.smarts import phenethylamines

# ---------------------------------------------------------------------------
# Registry — maps class names to their pattern modules
# ---------------------------------------------------------------------------
# Each module must expose get_patterns() -> list[dict] and
# get_exclusions() -> list[dict].
#
# To register a new drug class, import its module and add one entry:
#
#   from engine.smarts import cathinones
#   _REGISTRY["cathinones"] = cathinones
#

_REGISTRY: dict[str, Any] = {
    "phenethylamines": phenethylamines,
    # "cathinones":    cathinones,
    # "tryptamines":   tryptamines,
    # "benzodiazepines": benzodiazepines,
}


def get_all_classes() -> list[str]:
    """Return the names of all registered drug classes."""
    return list(_REGISTRY.keys())


def get_patterns(class_name: str) -> list[dict]:
    """Return the SMARTS inclusion patterns for *class_name*.

    Raises KeyError if the class is not registered.
    """
    return _REGISTRY[class_name].get_patterns()


def get_exclusions(class_name: str) -> list[dict]:
    """Return the exclusion entries for *class_name*.

    Raises KeyError if the class is not registered.
    """
    return _REGISTRY[class_name].get_exclusions()
