#!/usr/bin/env bash
set -e

mkdir -p data
fpm test --profile release
python3 test/plot_tests.py