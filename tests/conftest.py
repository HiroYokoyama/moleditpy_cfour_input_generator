import os
import sys

# Make the plugin package importable when running from the repo root and
# keep Qt offscreen for the dialog smoke test.
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
