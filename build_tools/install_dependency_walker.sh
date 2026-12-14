#!/bin/bash
set -e
curl -LO https://github.com/lucasg/Dependencies/releases/download/v1.11.1/Dependencies_x64_Release.zip
# unzip is gone from the windows-2025-vs2026 image as of 20261207.335.1
# (actions/runner-images#15504), so use Python's zipfile instead.
python -m zipfile -e Dependencies_x64_Release.zip Dependencies
