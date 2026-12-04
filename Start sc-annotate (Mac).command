#!/bin/bash
# Starts sc-annotate in the web browser. Close this window to stop the app.

cd "$(dirname "$0")" || exit 1

RSCRIPT="$(command -v Rscript)"
if [ -z "$RSCRIPT" ]; then
  for p in /usr/local/bin/Rscript /opt/homebrew/bin/Rscript /Library/Frameworks/R.framework/Resources/bin/Rscript; do
    if [ -x "$p" ]; then RSCRIPT="$p"; break; fi
  done
fi

if [ -z "$RSCRIPT" ]; then
  echo "R was not found. Install R from https://cran.r-project.org, then try again."
  read -r -p "Press Enter to close."
  exit 1
fi

"$RSCRIPT" launch/start_app.R
