#!/bin/bash
# public umbilicus JSON + reference tifxyz of segment PHerc0800/20251028222030 (~small; anonymous HTTPS)
cd "$(dirname "$0")/.."; source scripts/common.sh
$PY src/get_inputs.py
