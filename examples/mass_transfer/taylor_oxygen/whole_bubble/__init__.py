"""Oxygen transfer over the complete square-duct Taylor bubble."""
from pathlib import Path
import tomllib


PROTOCOL = tomllib.loads(Path(__file__).with_name('protocol.toml').read_text())
