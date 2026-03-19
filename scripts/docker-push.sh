#!/bin/bash

set -ex

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
REPO_ROOT="$(cd "$SCRIPT_DIR/.." && pwd)"
VERSION="0.1.0"
PUSH_TAG="us-docker.pkg.dev/broad-dsde-methods/switch-hitter/switch-hitter:${VERSION}"

docker buildx build \
    -t "${PUSH_TAG}" \
    --platform linux/amd64 \
    --push \
    "$REPO_ROOT"
