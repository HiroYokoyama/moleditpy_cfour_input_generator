#!/usr/bin/env python3
"""Release helper for the CFOUR Input Generator plugin.

Subcommands (used by .github/workflows/release.yml):

* ``verify``  — check that the requested version matches PLUGIN_VERSION
  in the plugin source.
* ``package`` — build the release ZIP (plugin package plus the files
  listed in scripts/release-config.json).
* ``publish`` — create the GitHub release for tag ``v<version>`` with
  the ZIP attached (requires the ``gh`` CLI, run in CI).
* ``notify``  — send a repository_dispatch to the moleditpy-plugins
  registry so the new release is picked up (best effort; needs the
  REGISTRY_PAT environment variable).
"""

from __future__ import annotations

import argparse
import fnmatch
import json
import os
import re
import subprocess
import sys
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
CONFIG = json.loads((ROOT / "scripts" / "release-config.json").read_text(encoding="utf-8"))


def plugin_version():
    source = (ROOT / CONFIG["source"]).read_text(encoding="utf-8")
    match = re.search(r'^PLUGIN_VERSION\s*=\s*"([^"]+)"', source, re.MULTILINE)
    if not match:
        raise SystemExit(f"PLUGIN_VERSION not found in {CONFIG['source']}")
    return match.group(1)


def cmd_verify(args):
    actual = plugin_version()
    if actual != args.version:
        raise SystemExit(
            f"Version mismatch: release requested {args.version}, "
            f"PLUGIN_VERSION is {actual}"
        )
    print(f"Version OK: {actual}")


def _included_files():
    package_dir = ROOT / CONFIG["package"]
    files = [p for p in sorted(package_dir.rglob("*")) if p.is_file()]
    for name in CONFIG.get("include", []):
        path = ROOT / name
        if path.is_file():
            files.append(path)
    excluded = CONFIG.get("exclude", [])
    return [
        p
        for p in files
        if not any(fnmatch.fnmatch(p.as_posix(), pat) for pat in excluded)
    ]


def cmd_package(args):
    cmd_verify(args)
    archive_name = CONFIG["archive"].format(version=args.version)
    dist = ROOT / "dist"
    dist.mkdir(exist_ok=True)
    archive = dist / archive_name
    with zipfile.ZipFile(archive, "w", zipfile.ZIP_DEFLATED) as zf:
        for path in _included_files():
            zf.write(path, path.relative_to(ROOT).as_posix())
    print(f"Built {archive} ({archive.stat().st_size} bytes)")


def cmd_publish(args):
    archive_name = CONFIG["archive"].format(version=args.version)
    archive = ROOT / "dist" / archive_name
    if not archive.is_file():
        raise SystemExit(f"Release archive not found: {archive} (run 'package' first)")
    subprocess.run(
        [
            "gh", "release", "create", f"v{args.version}",
            str(archive),
            "--title", f"{CONFIG['title']} v{args.version}",
            "--notes", f"{CONFIG['title']} v{args.version}",
        ],
        check=True,
    )


def cmd_notify(args):
    token = os.environ.get("REGISTRY_PAT")
    if not token:
        print("REGISTRY_PAT not set; skipping registry notification")
        return
    payload = json.dumps(
        {"event_type": "plugin-release", "client_payload": {"version": args.version}}
    )
    subprocess.run(
        [
            "gh", "api", "repos/HiroYokoyama/moleditpy-plugins/dispatches",
            "-X", "POST", "--input", "-",
        ],
        input=payload.encode("utf-8"),
        check=False,
        env={**os.environ, "GH_TOKEN": token},
    )


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    for name in ("verify", "package", "publish", "notify"):
        sub_parser = sub.add_parser(name)
        sub_parser.add_argument("--version", required=True)
    args = parser.parse_args(argv)
    {
        "verify": cmd_verify,
        "package": cmd_package,
        "publish": cmd_publish,
        "notify": cmd_notify,
    }[args.command](args)
    return 0


if __name__ == "__main__":
    sys.exit(main())
