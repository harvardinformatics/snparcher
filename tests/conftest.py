import os
import shutil
import subprocess
from pathlib import Path

import pytest

WORKFLOW_DIR = Path(__file__).parent.parent / "workflow"
WORKFLOW_PROFILE_DIR = Path(__file__).parent.parent / "workflow-profiles" / "default"
TEST_DATA_DIR = Path(__file__).parent / "data"
FIXTURES_DIR = (TEST_DATA_DIR / "fixtures").resolve()
# Default conda prefix — can be overridden via --conda-prefix
CONDA_PREFIX = (Path(__file__).parent.parent / ".snakemake" / "conda").resolve()
DEFAULT_WORKFLOW_PROFILE = object()


def pytest_addoption(parser):
    parser.addoption("--no-conda", action="store_true", default=False)
    parser.addoption("--dry-run-only", action="store_true", default=False)
    parser.addoption("--conda-prefix", action="store", default=None)


def pytest_configure(config):
    config.addinivalue_line("markers", "dry_run: mark test as dry-run only")
    config.addinivalue_line("markers", "full_run: mark test as requiring full execution")
    config.addinivalue_line("markers", "unit: mark test as a unit test using fixtures")


def pytest_collection_modifyitems(config, items):
    if config.getoption("--dry-run-only"):
        skip = pytest.mark.skip(reason="--dry-run-only specified")
        for item in items:
            markers = [m.name for m in item.iter_markers()]
            if "full_run" in markers or "unit" in markers:
                item.add_marker(skip)


def _fixture_state():
    """Size and mtime of every file under FIXTURES_DIR, keyed by relative path."""
    state = {}
    for dirpath, dirnames, filenames in os.walk(FIXTURES_DIR):
        # `pixi run setup-test-envs` uses this directory as Snakemake's
        # workdir, so it holds Snakemake's own state; that is not a fixture.
        dirnames[:] = [d for d in dirnames if not d.startswith(".snakemake")]
        for name in filenames:
            path = Path(dirpath, name)
            info = path.lstat()
            state[str(path.relative_to(FIXTURES_DIR))] = (info.st_size, info.st_mtime_ns)
    return state


@pytest.fixture(autouse=True)
def fixtures_unchanged():
    """Fail any test that modifies, adds or deletes a file under FIXTURES_DIR.

    Tests run the workflow on fixtures placed in a temporary workdir; whatever
    it rebuilds must land there. Under pytest-xdist a change is reported by
    every test that was running when it happened, so rerun those alone to
    find the one responsible.
    """
    before = _fixture_state()
    yield
    after = _fixture_state()
    changed = sorted(p for p in before.keys() | after.keys() if before.get(p) != after.get(p))
    if changed:
        pytest.fail(
            "Test changed files under tests/data/fixtures (undo with "
            "`git restore tests/data/fixtures`, and delete any it added):\n  "
            + "\n  ".join(changed)
        )


class SnakemakeRunner:
    def __init__(
        self,
        workdir,
        use_conda=True,
        snakefile=None,
        conda_prefix=None,
        workflow_profile=DEFAULT_WORKFLOW_PROFILE,
    ):
        self.snakefile = Path(snakefile) if snakefile else WORKFLOW_DIR / "Snakefile"
        self.workdir = Path(workdir)
        self.use_conda = use_conda
        if workflow_profile is DEFAULT_WORKFLOW_PROFILE:
            self.workflow_profile = WORKFLOW_PROFILE_DIR if snakefile is None else None
        else:
            self.workflow_profile = Path(workflow_profile) if workflow_profile else None
        if conda_prefix:
            self.conda_prefix = Path(conda_prefix).resolve()
        else:
            self.conda_prefix = CONDA_PREFIX
        # The one mtime every fixture placed in the workdir gets; see _stamp.
        self.fixture_mtime_ns = max(mtime for _size, mtime in _fixture_state().values())

        # Symlink test data so sample sheets with relative paths resolve
        test_data_link = self.workdir / "tests" / "data"
        test_data_link.parent.mkdir(parents=True, exist_ok=True)
        if not test_data_link.exists():
            test_data_link.symlink_to(TEST_DATA_DIR.resolve())

    def link_fixtures(self, *paths):
        """Symlink specific fixture paths into the workdir.

        Each path is relative to FIXTURES_DIR. Examples:
            "config"                -> workdir/config
            "data"                  -> workdir/data
            "results/reference"     -> workdir/results/reference
            "results/bams/markdup"  -> workdir/results/bams/markdup

        A directory is recreated as real directories holding one symlink per
        file, never as a symlink to the fixture directory. Snakemake deletes
        an output before rebuilding it: through a directory symlink that
        deletes the tracked fixture and writes the new output in its place,
        while deleting a file symlink removes only the link.
        """
        for rel_path in paths:
            src = FIXTURES_DIR / rel_path
            if not src.exists():
                raise FileNotFoundError(f"Fixture not found: {src}")

            dest = self.workdir / rel_path
            if src.is_dir():
                self._mirror_dir(src, dest)
                continue

            dest.parent.mkdir(parents=True, exist_ok=True)
            if dest.exists() or dest.is_symlink():
                continue
            dest.symlink_to(src.resolve())
            self._stamp(dest)

    def _mirror_dir(self, src, dest):
        """Recreate directory src at dest with a symlink for each file."""
        placed = []
        for dirpath, _dirnames, filenames in os.walk(src):
            dest_dir = dest / Path(dirpath).relative_to(src)
            dest_dir.mkdir(parents=True, exist_ok=True)
            placed.append(dest_dir)
            for name in filenames:
                link = dest_dir / name
                if link.exists() or link.is_symlink():
                    continue
                link.symlink_to(Path(dirpath, name).resolve())
                placed.append(link)
        # Only once every entry exists: adding one moves its directory's mtime.
        for path in placed:
            self._stamp(path)

    def _stamp(self, path):
        """Give a fixture placed in the workdir the newest fixture's mtime.

        Snakemake rebuilds an output when an input is newer than it, and
        fixtures keep the mtimes their checkout gave them. Git writes files in
        path order, not the order the workflow made them, so on a fresh clone
        my_organism.dict predates my_organism.fa.gz and looks stale, and so
        does everything downstream of it. Snakemake reads a symlinked output's
        own mtime but a symlinked input's target's, so stamping every link,
        mirrored directory and copy with the newest fixture's mtime leaves
        none of them newer than another. Files a test writes are newer than
        every fixture, so they still rebuild what they should.
        """
        if os.utime in os.supports_follow_symlinks:
            mtime = self.fixture_mtime_ns
            os.utime(path, ns=(mtime, mtime), follow_symlinks=False)

    def copy_fixtures(self, *paths):
        """Copy fixture paths into the workdir.

        For a test that needs real files rather than links; like links, the
        copies get the newest fixture's mtime.
        """
        for rel_path in paths:
            src = FIXTURES_DIR / rel_path
            if not src.exists():
                raise FileNotFoundError(f"Fixture not found: {src}")

            dest = self.workdir / rel_path
            dest.parent.mkdir(parents=True, exist_ok=True)
            if src.is_dir():
                shutil.copytree(src, dest, dirs_exist_ok=True)
                for dirpath, dirnames, filenames in os.walk(dest):
                    for name in [*dirnames, *filenames]:
                        self._stamp(Path(dirpath, name))
                self._stamp(dest)
            else:
                shutil.copy2(src, dest)
                self._stamp(dest)

    def run(
        self,
        target,
        configfile=None,
        samples=None,
        extra_args=None,
        config_overrides=None,
        extra_env=None,
    ):
        if isinstance(target, str):
            targets = [target]
        else:
            targets = list(target)

        if configfile is None:
            configfile = FIXTURES_DIR / "config" / "config.yaml"

        runtime_cache = self.workdir / ".snakemake-runtime-cache"
        runtime_cache.mkdir(parents=True, exist_ok=True)

        cmd = [
            "snakemake",
            "--show-failed-logs",
            "-s",
            str(self.snakefile.resolve()),
            "--configfile",
            str(Path(configfile).resolve()),
            "--cores",
            "1",
            "--directory",
            str(self.workdir),
            "--runtime-source-cache-path",
            str(runtime_cache),
            "-p",
            *targets,
        ]

        config_pairs = []
        if samples:
            config_pairs.append(f"samples={Path(samples).resolve()}")
        if config_overrides:
            for key, value in config_overrides.items():
                config_pairs.append(f"{key}={value}")
        if config_pairs:
            cmd.extend(["--config"] + config_pairs)

        if self.workflow_profile:
            cmd.extend(["--workflow-profile", str(self.workflow_profile.resolve())])

        if self.use_conda:
            cmd.extend(["--use-conda", "--conda-prefix", str(self.conda_prefix)])

        if extra_args:
            cmd.extend(extra_args)

        env = os.environ.copy()
        env.setdefault("XDG_CACHE_HOME", str(self.workdir / ".cache"))
        if extra_env:
            env.update(extra_env)
        # Snakemake requires a `singularity` binary whenever Apptainer is
        # enabled, even for a dry run, and CI runners have none. A dry run only
        # reads its version, so a stub that prints one is enough.
        if "--use-apptainer" in cmd and "--dry-run" in cmd and not shutil.which("singularity"):
            stub_dir = self.workdir / ".apptainer-stub"
            stub_dir.mkdir(exist_ok=True)
            stub = stub_dir / "singularity"
            stub.write_text("#!/bin/sh\necho 'apptainer version 1.3.4'\n")
            stub.chmod(0o755)
            env["PATH"] = f"{stub_dir}{os.pathsep}{env['PATH']}"
        result = subprocess.run(cmd, capture_output=True, text=True, env=env)
        return SnakemakeResult(result, self.workdir)

    def dry_run(self, target, **kwargs):
        extra = kwargs.pop("extra_args", None) or []
        extra.append("--dry-run")
        return self.run(target, extra_args=extra, **kwargs)


class SnakemakeResult:
    def __init__(self, result, workdir):
        self.workdir = Path(workdir)
        self.returncode = result.returncode
        self.stdout = result.stdout
        self.stderr = result.stderr

    @property
    def succeeded(self):
        return self.returncode == 0

    def assert_success(self):
        assert self.succeeded, f"Snakemake failed:\nstdout: {self.stdout}\nstderr: {self.stderr}"

    def assert_output_exists(self, *paths):
        for path in paths:
            full_path = self.workdir / path
            assert full_path.exists(), f"Expected output not found: {path}"

    def print_log(self):
        if self.stdout:
            print(f"\n--- stdout ---\n{self.stdout}")
        if self.stderr:
            print(f"\n--- stderr ---\n{self.stderr}")
