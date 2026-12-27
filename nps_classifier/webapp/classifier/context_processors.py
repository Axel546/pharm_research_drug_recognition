"""Template context for app version and git commit."""

from __future__ import annotations

import os
import subprocess

from engine import __version__


def _git_commit() -> str:
    railway_sha = os.environ.get("RAILWAY_GIT_COMMIT_SHA", "").strip()
    if railway_sha:
        return railway_sha[:7]
    try:
        completed = subprocess.run(
            ["git", "rev-parse", "--short", "HEAD"],
            check=False,
            capture_output=True,
            text=True,
            timeout=2,
        )
    except (OSError, subprocess.TimeoutExpired):
        return ""
    if completed.returncode != 0:
        return ""
    return completed.stdout.strip()


def app_version(request):
    """Expose version and optional commit hash to every template."""
    return {
        "app_version": __version__,
        "app_commit": _git_commit(),
    }
