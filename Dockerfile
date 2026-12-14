# The served image: the API, the built interface, and nothing else.
#
# Two stages because the interface needs Node to build and nothing at run time.
# What leaves this file is one Python image with the compiled Angular bundle
# copied in, so the demo is a single container and a single port.
#
# What is deliberately NOT in the image: the bundle under data/service. It is
# derived ChEMBL data under CC BY-SA 3.0 and it is rebuilt per deployment by
# scripts/14_export_service_artifacts.py, so docker-compose.yml mounts it
# read-only instead. An image that carried it would be a copy of the licensed
# tables with no obvious place for the attribution, and it would go stale
# silently -- the failure src/dti/artifacts.py exists to prevent.

# --- Stage 1: the interface ------------------------------------------------
# Pinned to a patch release so the build is the same on the defence-day laptop.
# package-lock.json is what pins the dependency tree; this tag only pins the
# toolchain that reads it.
FROM node:22.9.0-alpine AS web

WORKDIR /build

# Copied before the sources so a change to a component does not reinstall
# 1000 packages.
COPY web/package.json web/package-lock.json ./
RUN npm ci

COPY web/ ./
RUN npm run build

# --- Stage 2: the service --------------------------------------------------
# Python 3.12.10, the version requirements.txt names.
FROM python:3.12.10-slim AS service

# PYTHONDONTWRITEBYTECODE: the filesystem is read-only to the app user anyway.
# PYTHONUNBUFFERED: uvicorn's log has to reach `docker logs` while the demo is
# running, not after it stops.
ENV PYTHONDONTWRITEBYTECODE=1 \
    PYTHONUNBUFFERED=1 \
    PIP_NO_CACHE_DIR=1

WORKDIR /app

# LightGBM links against OpenMP and python:slim does not carry it. Without
# this the image builds, starts, and then throws
# `OSError: libgomp.so.1: cannot open shared object file` at the first
# request that touches the model -- i.e. all of them. It is a system library,
# so pip cannot supply it and requirements-service.txt cannot record it.
RUN apt-get update \
    && apt-get install -y --no-install-recommends libgomp1 \
    && rm -rf /var/lib/apt/lists/*

# Only the runtime pins. See requirements-service.txt for why this is not
# requirements.txt.
COPY requirements-service.txt ./
RUN pip install --no-cache-dir -r requirements-service.txt

# The code. Copied after the install so editing a module does not reinstall
# RDKit.
COPY src/ ./src/
COPY api/ ./api/
COPY config/ ./config/

# The interface, already compiled. api/main.py serves it from this exact path
# (see WEB_DIST there); if it is missing the API still answers, it just has no
# root page.
COPY --from=web /build/dist/web/browser ./web/dist/web/browser

# The mount point for the bundle. Created here so the container starts even
# when nothing is mounted: the API then reports ready: false rather than
# failing to boot, which is a readable message on a projector.
RUN mkdir -p /app/data/service

# Not root: the container only ever reads.
RUN useradd --create-home --uid 10001 service
USER service

EXPOSE 8000

# Checked from inside the container, with no curl installed and no network
# beyond localhost.
HEALTHCHECK --interval=30s --timeout=5s --start-period=40s --retries=3 \
    CMD python -c "import urllib.request, sys; sys.exit(0 if urllib.request.urlopen('http://127.0.0.1:8000/health', timeout=4).status == 200 else 1)"

# One worker: the bundle is held in memory per process (roughly 50 MB of
# fingerprints), and a demo serves one person.
CMD ["uvicorn", "api.main:app", "--host", "0.0.0.0", "--port", "8000", "--workers", "1"]
