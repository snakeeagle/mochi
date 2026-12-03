"""Make the archived package importable: ``pytest archive/legacy_models/tests``."""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
