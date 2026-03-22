"""
WSGI config for the NPS classifier web application.
"""

import os

os.environ.setdefault("DJANGO_SETTINGS_MODULE", "webapp.nps_web.settings")

from django.core.wsgi import get_wsgi_application  # noqa: E402

application = get_wsgi_application()
