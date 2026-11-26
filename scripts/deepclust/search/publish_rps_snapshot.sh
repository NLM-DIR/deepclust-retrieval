#!/usr/bin/env bash
set -euo pipefail
if [ "$#" -ne 2 ]; then
    echo 'Usage: publish_rps_snapshot.sh REPO FIGURE' >&2
    exit 2
fi
cd "$1"
figure=$2
if git diff --quiet -- "$figure"; then
    echo 'Figure was not updated; nothing to publish.' >&2
    exit 1
fi
git add -- "$figure"
git -c user.email=tolstoy@nih.gov commit --only -m 'Update RPS distribution snapshot' -- "$figure"
git push
