"""The packaging contract -- stage 9, demo fallback 1.

These tests do not build an image. Docker is not available in CI and a build
takes minutes; what breaks a demo is not a failed build, it is a build that
succeeds while quietly serving the wrong thing. So these hold the three places
where the image and the repository have to agree:

1. Every runtime pin equals the pin in requirements.txt. A service that
   fingerprints the query molecule with a different RDKit than the bundle was
   built with answers a different question than the one the thesis measured,
   and nothing in the response would say so.
2. The mount path in docker-compose.yml equals `paths.service` resolved
   against the image's working directory. If they drift, the bundle is simply
   absent and /health reports ready: false -- survivable, but on the defence
   day it is five silent minutes.
3. The image installs none of the heavy stack. K69 fixes the served model as
   M0 precisely so that torch stays out of the deployment; a stray pin would
   undo that decision without anyone noticing until the image was two
   gigabytes.
"""

from __future__ import annotations

import re
from pathlib import Path

import pytest
import yaml

REPO_ROOT = Path(__file__).resolve().parents[1]
RESEARCH_PINS = REPO_ROOT / "requirements.txt"
SERVICE_PINS = REPO_ROOT / "requirements-service.txt"
COMPOSE = REPO_ROOT / "docker-compose.yml"
DOCKERFILE = REPO_ROOT / "Dockerfile"

# The working directory the Dockerfile sets. dti.config resolves paths against
# the repository root, which inside the image is this directory.
IMAGE_WORKDIR = "/app"

# Packages the service must never install. torch and transformers are M1's;
# matplotlib and seaborn draw the thesis figures; pytest and httpx are the test
# environment's.
FORBIDDEN_IN_SERVICE = {
    "torch",
    "transformers",
    "tokenizers",
    "safetensors",
    "huggingface-hub",
    "matplotlib",
    "seaborn",
    "biopython",
    "pytest",
    "httpx",
}


def read_pins(path: Path) -> dict[str, str]:
    """Package name (lower-cased, extras dropped) to its pinned version."""
    pins: dict[str, str] = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        line = line.split("#", 1)[0].strip()
        if not line or line.startswith("-"):
            continue
        match = re.fullmatch(r"([A-Za-z0-9._-]+)(\[[^\]]+\])?==([^\s;]+)", line)
        assert match, f"{path.name}: unpinned or unparsed requirement {line!r}"
        pins[match.group(1).lower()] = match.group(3)
    return pins


@pytest.fixture(scope="module")
def service_pins() -> dict[str, str]:
    return read_pins(SERVICE_PINS)


@pytest.fixture(scope="module")
def research_pins() -> dict[str, str]:
    return read_pins(RESEARCH_PINS)


def test_the_service_pins_are_a_subset_of_the_research_pins(
    service_pins: dict[str, str], research_pins: dict[str, str]
) -> None:
    """Every runtime package is also in requirements.txt, at the same version.

    The bundle is built by the research environment and read by the service,
    so RDKit, LightGBM and scikit-learn have to be the same release on both
    sides of that handover.
    """
    missing = sorted(set(service_pins) - set(research_pins))
    assert not missing, (
        "requirements-service.txt pins packages requirements.txt does not: "
        f"{missing}. Add them there first, so the environment that builds the "
        "bundle and the image that serves it agree."
    )

    disagreements = {
        name: (research_pins[name], version)
        for name, version in service_pins.items()
        if research_pins[name] != version
    }
    assert not disagreements, (
        "the two requirement files disagree (research, service): "
        f"{disagreements}"
    )


def test_the_service_installs_nothing_from_the_heavy_stack(
    service_pins: dict[str, str],
) -> None:
    """K69: the served model is M0 and the service imports no torch."""
    present = sorted(FORBIDDEN_IN_SERVICE & set(service_pins))
    assert not present, (
        f"requirements-service.txt installs {present}, which K69 keeps out of "
        "the deployment. The request path needs none of them."
    )


def test_the_service_pins_everything_the_request_path_imports(
    service_pins: dict[str, str],
) -> None:
    """A missing pin here is an ImportError on the first request, not at boot.

    scikit-learn and scipy are in this list because the bundle stores a
    LGBMRegressor -- the scikit-learn API -- so unpickling it imports both.
    rdkit is here because the query molecule is fingerprinted per request,
    through dti.molecules, which is imported lazily.
    """
    required = {
        "fastapi",
        "uvicorn",
        "joblib",
        "lightgbm",
        "scikit-learn",
        "scipy",
        "numpy",
        "pandas",
        "pyarrow",
        "pyyaml",
        "rdkit",
    }
    missing = sorted(required - set(service_pins))
    assert not missing, f"requirements-service.txt is missing {missing}"


def test_the_compose_mount_matches_the_configured_bundle_path() -> None:
    """docker-compose.yml mounts the bundle where dti.config looks for it."""
    compose = yaml.safe_load(COMPOSE.read_text(encoding="utf-8"))
    config = yaml.safe_load(
        (REPO_ROOT / "config" / "config.yaml").read_text(encoding="utf-8")
    )

    configured = config["paths"]["service"]
    expected = f"{IMAGE_WORKDIR}/{configured}"

    mounts = compose["services"]["service"]["volumes"]
    targets = [str(mount).split(":")[1] for mount in mounts]
    assert expected in targets, (
        f"config.yaml puts the bundle at {configured!r}, which is {expected!r} "
        f"inside the image, but docker-compose.yml mounts {targets}"
    )


def test_the_bundle_is_mounted_read_only() -> None:
    """The service only reads the bundle, and a demo should not damage it."""
    compose = yaml.safe_load(COMPOSE.read_text(encoding="utf-8"))
    mounts = [
        str(mount) for mount in compose["services"]["service"]["volumes"]
    ]
    bundle = [mount for mount in mounts if "/data/service" in mount]
    assert bundle, "docker-compose.yml mounts no bundle"
    for mount in bundle:
        assert mount.endswith(":ro"), f"{mount} is writable"


def test_the_dockerfile_installs_only_the_runtime_requirements() -> None:
    """The image must not fall back to requirements.txt."""
    text = DOCKERFILE.read_text(encoding="utf-8")
    installs = re.findall(r"pip install[^\n]*-r\s+(\S+)", text)
    assert installs, "the Dockerfile installs no requirements file"
    for target in installs:
        assert target == "requirements-service.txt", (
            f"the Dockerfile installs {target!r}; the image is pinned by "
            "requirements-service.txt"
        )


def test_the_dockerfile_copies_the_built_interface_where_the_api_serves_it() -> None:
    """api.main.WEB_DIST and the Dockerfile's COPY have to be the same path."""
    from api.main import WEB_DIST

    relative = WEB_DIST.relative_to(REPO_ROOT).as_posix()
    text = DOCKERFILE.read_text(encoding="utf-8")
    copies = re.findall(r"COPY --from=web\s+\S+\s+(\S+)", text)
    assert copies, "the Dockerfile copies no built interface"

    wanted = {f"./{relative}", f"{IMAGE_WORKDIR}/{relative}"}
    assert wanted & set(copies), (
        f"api/main.py serves the interface from {relative!r}, the Dockerfile "
        f"copies it to {copies}"
    )


def test_the_image_does_not_carry_the_data_directory() -> None:
    """Derived ChEMBL tables are mounted under their licence, never baked in."""
    ignored = {
        line.strip()
        for line in (REPO_ROOT / ".dockerignore").read_text(encoding="utf-8").splitlines()
        if line.strip() and not line.startswith("#")
    }
    assert "data/" in ignored, ".dockerignore lets data/ into the build context"

    text = DOCKERFILE.read_text(encoding="utf-8")
    copied = re.findall(r"^COPY (?!--from)(\S+)", text, flags=re.MULTILINE)
    assert "data/" not in copied and "data" not in copied, (
        "the Dockerfile copies the data directory into the image"
    )


def test_the_container_does_not_run_as_root() -> None:
    text = DOCKERFILE.read_text(encoding="utf-8")
    users = re.findall(r"^USER\s+(\S+)", text, flags=re.MULTILINE)
    assert users, "the Dockerfile never drops root"
    assert users[-1] != "root", "the image runs as root"


def test_the_api_document_names_the_reliability_flags_the_code_emits() -> None:
    """docs/07_api.md is shipped documentation, so it drifts like code.

    The three flags are the user-visible half of signal 2. If one is renamed in
    dti.conformal and the document keeps the old wording, a reader integrating
    against the API switches on a string the service never sends -- and the
    failure is a branch that silently never fires, not an error.
    """
    import sys

    sys.path.insert(0, str(REPO_ROOT / "src"))
    from dti.conformal import GREY, INSUFFICIENT, RELIABLE

    document = (REPO_ROOT / "docs" / "07_api.md").read_text(encoding="utf-8")
    for flag in (RELIABLE, GREY, INSUFFICIENT):
        assert flag in document, (
            f"docs/07_api.md does not name the flag {flag!r} that "
            "dti.conformal emits"
        )
