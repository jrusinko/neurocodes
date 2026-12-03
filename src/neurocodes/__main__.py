"""``python -m neurocodes`` is the same as the ``neurocodes`` command."""

import sys

from .cli import main

sys.exit(main())
