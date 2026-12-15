#!/bin/sh
# docker run ... IMAGE           runs the pipeline (settings from -e or CONFIG_FILE)
# docker run ... IMAGE --help    the pipeline's help
# docker run ... IMAGE gui       the setup app on port 3838 (README: GUI)
# With --user, Docker sets HOME=/ (not writable), so packages that cache
# files (e.g. sass for the GUI's theme) fail to create ~/.cache.
[ -w "${HOME:-/}" ] || export HOME=/tmp
if [ "$1" = "gui" ]; then
  exec Rscript -e 'shiny::runApp("app", host = "0.0.0.0", port = 3838, launch.browser = FALSE)'
fi
exec Rscript notame-workflow.r "$@"
