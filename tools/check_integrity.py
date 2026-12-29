#!/usr/bin/env python3
"""Check the complete distributed file set and its bytes, without requiring Git.

Run --update after an intentional repository change to refresh files.json.
Generated files follow the root .gitignore; symbolic links are never distributed.
"""
from pathlib import Path
import argparse
import fnmatch
import hashlib
import json
import os

ROOT = Path(__file__).resolve().parents[1]
MANIFEST = 'verification/files.json'


def main():
    arguments = read_arguments()
    files = collect_files(ROOT)
    if arguments.update:
        write_manifest(files)
    else:
        verify_manifest(files)


def read_arguments():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--update', action='store_true')
    return parser.parse_args()


def collect_files(root):
    """Inventory every non-generated file, including files newly added without Git."""
    patterns = read_ignore_patterns(root)
    files = []
    for directory, folders, names in os.walk(root, followlinks=False):
        parent = Path(directory)
        folders[:] = [name for name in folders
                      if not excluded(parent / name, root, patterns, directory=True)]
        for name in sorted(folders):
            reject_symlink(parent / name)
        for name in names:
            path = parent / name
            if excluded(path, root, patterns, directory=False):
                continue
            reject_symlink(path)
            relative = path.relative_to(root).as_posix()
            if relative != MANIFEST:
                data = path.read_bytes()
                files.append({'path': relative, 'bytes': len(data),
                              'sha256': hashlib.sha256(data).hexdigest()})
    return sorted(files, key=lambda row: row['path'])


def write_manifest(files):
    (ROOT / MANIFEST).write_text(json.dumps({'format': 1, 'files': files}, indent=2) + '\n')
    print('Updated inventory:', len(files), 'distributed files.')


def verify_manifest(files):
    saved = json.loads((ROOT / MANIFEST).read_text())['files']
    expected = {row['path']: row for row in saved}
    actual = {row['path']: row for row in files}
    if len(expected) != len(saved):
        raise SystemExit('Duplicate paths in the inventory.')
    errors = []
    for name in sorted(expected.keys() | actual.keys()):
        if name not in expected:
            errors.append('Unlisted: ' + name)
        elif name not in actual:
            errors.append('Missing: ' + name)
        elif expected[name] != actual[name]:
            errors.append('Changed: ' + name)
    if errors:
        raise SystemExit('\n'.join(errors))
    print('PASS:', len(files), 'distributed files; inventory and checksums match.')


def read_ignore_patterns(root):
    """Use the simple name and directory patterns in this repository's .gitignore."""
    patterns = [line.strip() for line in (root / '.gitignore').read_text().splitlines()
                if line.strip() and not line.lstrip().startswith('#')]
    if any(line.startswith('!') or '/' in line.rstrip('/') for line in patterns):
        raise ValueError('Integrity inventory requires name-only .gitignore patterns.')
    return ['.git/'] + patterns


def excluded(path, root, patterns, directory):
    for pattern in patterns:
        if pattern.endswith('/') and not directory:
            continue
        if fnmatch.fnmatchcase(path.name, pattern.rstrip('/')):
            return True
    return False


def reject_symlink(path):
    if path.is_symlink():
        raise SystemExit('Symbolic link is not self-contained: ' + path.name)


if __name__ == '__main__':
    main()
