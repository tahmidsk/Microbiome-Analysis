#!/usr/bin/env bash
set -e
cd "$(dirname "$0")"
PORT="${PORT:-8550}"
echo "Starting Microbiome, PICRUSt2 & AMR Figure Studio on http://localhost:${PORT} ..."
exec /usr/bin/python3 app.py
