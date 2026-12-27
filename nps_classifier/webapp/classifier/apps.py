"""Django app config for the classifier."""

from __future__ import annotations

import os
import sys

from django.apps import AppConfig


class ClassifierConfig(AppConfig):
    default_auto_field = "django.db.models.BigAutoField"
    name = "webapp.classifier"

    def ready(self) -> None:
        """Log versions once at startup so Railway deploy logs show them."""
        import django
        import rdkit

        from engine import __version__

        commit = os.environ.get("RAILWAY_GIT_COMMIT_SHA", "").strip() or "unknown"
        print(
            f"NPS Classifier {__version__} | commit {commit} | "
            f"RDKit {rdkit.__version__} | Django {django.get_version()} | "
            f"Python {sys.version.split()[0]}",
            flush=True,
        )
