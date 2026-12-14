#!/bin/sh
# Jericho WorldSim (macOS/Linux): same as START_HERE.bat
cd "$(dirname "$0")" && exec python3 start.py "$@"
