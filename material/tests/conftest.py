import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
MATERIAL_DIR = os.path.dirname(HERE)
REPO = os.path.dirname(MATERIAL_DIR)
for p in (MATERIAL_DIR, HERE):
    if p not in sys.path:
        sys.path.insert(0, p)
