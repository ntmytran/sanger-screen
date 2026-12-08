#!/bin/bash
# Double-click this file to start the Sanger clone screen.
# The first run sets things up and needs an internet connection;
# after that, only fetching a new gene reference needs internet.

cd "$(dirname "$0")" || exit 1
echo "=============================================="
echo "  Sanger clone screen - starting up"
echo "=============================================="
echo

PY=""
for c in python3.12 python3.11 python3.10 python3; do
    if command -v "$c" >/dev/null 2>&1; then PY="$c"; break; fi
done
if [ -z "$PY" ]; then
    echo "Python 3 is not installed on this Mac."
    echo
    echo "  1. Go to  https://www.python.org/downloads/"
    echo "  2. Download and install Python 3 for macOS"
    echo "  3. Double-click this file again"
    echo
    read -r -p "Press Return to close this window. "
    exit 1
fi
echo "Using $($PY --version)"

if [ ! -d .venv ]; then
    echo "First run: creating a private Python environment (about a minute)..."
    "$PY" -m venv .venv || { echo "Could not create it."; read -r; exit 1; }
fi
# shellcheck disable=SC1091
source .venv/bin/activate

if ! python -c "import flask, Bio" >/dev/null 2>&1; then
    echo "Installing the two packages this tool needs:"
    python -m pip install --upgrade pip --progress-bar on
    python -m pip install -r requirements.txt --progress-bar on || {
        echo
        echo "Installation failed. Are you connected to the internet?"
        read -r -p "Press Return to close this window. "
        exit 1
    }
fi

echo
python 20261202_sanger_screen_web.py
echo
read -r -p "The tool has stopped. Press Return to close this window. "
