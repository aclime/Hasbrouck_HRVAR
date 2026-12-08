import sys
from pathlib import Path

EXT = Path(__file__).resolve().parent.parent
for p in (str(EXT), str(EXT.parent.parent), str(Path(__file__).resolve().parent)):
    if p not in sys.path:
        sys.path.insert(0, p)
