"""Load KEY=VALUE lines from the repo's .env into os.environ, if the file exists."""
import os
import re
from pathlib import Path

ENV_FILE = Path(__file__).resolve().parent.parent / ".env"


def load_dotenv(path=ENV_FILE):
    """Set each variable from *path* unless it is already set in the shell."""
    # shortcut: no multi-line values or ${VAR} expansion; switch to python-dotenv if those are ever needed
    if not path.is_file():
        return
    # utf-8-sig: a Windows editor's byte order mark would otherwise be part of the first variable's name
    for line in path.read_text(encoding="utf-8-sig").splitlines():
        line = line.strip()
        if not line or line.startswith("#") or "=" not in line:
            continue
        key, value = line.removeprefix("export ").split("=", 1)
        # A comment after the value is not part of it (KEY=abc # note, KEY="abc" # note); the # in abc#123 is.
        quoted = re.fullmatch(r"""\s*(["'])(.*?)\1(\s+#.*)?""", value)
        value = quoted.group(2) if quoted else re.split(r"\s+#", value, maxsplit=1)[0].strip()
        os.environ.setdefault(key.strip(), value.strip("'\""))
