import hashlib
import json
from pathlib import Path
import subprocess

ROOT = Path(__file__).resolve().parents[2]

def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()

def write_json(path, value):
    Path(path).write_text(json.dumps(value, indent=2, sort_keys=True) + '\n')

def identity_hash(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True).encode()).hexdigest()[:12]

def git_state():
    def git(*args):
        return subprocess.run(['git', *args], cwd=ROOT, capture_output=True, text=True, check=True).stdout.strip()
    return {'commit': git('rev-parse', 'HEAD'), 'dirty': bool(git('status', '--porcelain'))}

def complete(directory, metadata):
    metadata = {**metadata, 'git': git_state(), 'artifacts': {
        str(p.relative_to(directory)): sha(p) for p in sorted(directory.rglob('*'))
        if p.is_file() and p.name != 'manifest.json'}}
    write_json(directory / 'manifest.json', metadata)

def verify(directory):
    manifest = json.loads((directory / 'manifest.json').read_text())
    for name, expected in manifest['artifacts'].items():
        if sha(directory / name) != expected:
            raise ValueError(f'Artifact hash mismatch: {name}')
    return manifest
