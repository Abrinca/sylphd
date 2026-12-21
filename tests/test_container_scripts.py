"""Tests for deploy/container/ helper scripts."""

from __future__ import annotations

import os
import stat
import subprocess
from pathlib import Path

import pytest

CONTAINER_DIR = Path(__file__).resolve().parent.parent / "deploy" / "container"
SCRIPTS = ("sylphd-setup", "sylphd-serve", "sylphd-serve-caddy")


@pytest.mark.parametrize("name", SCRIPTS)
def test_bash_syntax(name: str) -> None:
    res = subprocess.run(["bash", "-n", str(CONTAINER_DIR / name)], capture_output=True, text=True)
    assert res.returncode == 0, res.stderr


def _make_stub_bin(tmp_path: Path, name: str, body: str) -> Path:
    path = tmp_path / name
    path.write_text(f"#!/usr/bin/env bash\n{body}\n", encoding="utf-8")
    path.chmod(path.stat().st_mode | stat.S_IEXEC)
    return path


def test_sylphd_serve_globdb_preset(tmp_path: Path) -> None:
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    _make_stub_bin(bin_dir, "sylphd", 'printf "%s\\n" "$@"')

    env = {
        **os.environ,
        "PATH": f"{bin_dir}:{os.environ['PATH']}",
        "SYLPHD_PRESET": "globdb",
    }
    res = subprocess.run(
        [str(CONTAINER_DIR / "sylphd-serve"), "--log-level", "warning"],
        env=env,
        capture_output=True,
        text=True,
        check=True,
    )
    args = res.stdout.splitlines()
    assert args[0] == "serve"
    assert "globdb=/data/globdb_r232_sylph_v2_c200.syl2db" in args
    assert "uhgv=/data/uhgv_c200_dbv1.syldb" in args
    assert "fungi=/data/fungi-refseq-2025-10-11-c200-dbv1.syldb" in args
    assert "/data/meta-globdb-r232.sqlite" in args
    assert "0.0.0.0:8080" in args
    assert args[-2:] == ["--log-level", "warning"]


def test_sylphd_serve_custom_db_skips_preset(tmp_path: Path) -> None:
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    _make_stub_bin(bin_dir, "sylphd", 'printf "%s\\n" "$@"')

    env = {**os.environ, "PATH": f"{bin_dir}:{os.environ['PATH']}"}
    res = subprocess.run(
        [str(CONTAINER_DIR / "sylphd-serve"), "--db", "/custom.syldb"],
        env=env,
        capture_output=True,
        text=True,
        check=True,
    )
    args = res.stdout.splitlines()
    assert "/custom.syldb" in args
    assert not any("globdb" in a for a in args)


def test_sylphd_serve_caddy_requires_domain() -> None:
    env = {k: v for k, v in os.environ.items() if k != "SYLPHD_DOMAIN"}
    res = subprocess.run(
        [str(CONTAINER_DIR / "sylphd-serve-caddy")],
        env=env,
        capture_output=True,
        text=True,
    )
    assert res.returncode != 0
    assert "SYLPHD_DOMAIN" in res.stderr


def test_sylphd_serve_caddy_fails_fast_if_sylphd_exits(tmp_path: Path) -> None:
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    _make_stub_bin(bin_dir, "sylphd-serve", "exit 42")

    env = {
        **os.environ,
        "PATH": f"{bin_dir}:{os.environ['PATH']}",
        "SYLPHD_DOMAIN": "sylphd.example.org",
    }
    res = subprocess.run(
        [str(CONTAINER_DIR / "sylphd-serve-caddy")],
        env=env,
        capture_output=True,
        text=True,
    )
    assert res.returncode == 42


def test_sylphd_serve_caddy_exits_nonzero_if_sylphd_exits_zero(tmp_path: Path) -> None:
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    _make_stub_bin(bin_dir, "sylphd-serve", "exit 0")

    env = {
        **os.environ,
        "PATH": f"{bin_dir}:{os.environ['PATH']}",
        "SYLPHD_DOMAIN": "sylphd.example.org",
    }
    res = subprocess.run(
        [str(CONTAINER_DIR / "sylphd-serve-caddy")],
        env=env,
        capture_output=True,
        text=True,
    )
    assert res.returncode == 1
