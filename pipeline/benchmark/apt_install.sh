#!/usr/bin/env bash
# apt_install.sh PKG ... : apt-get install with retries. On some GitHub runners `apt-get update` reaches only
# packages.microsoft.com and the Ubuntu archive index is missing, so `install` fails with "Unable to locate
# package" (run 48653057192). Retry update + install, and exit non-zero if every attempt fails.
set -u
for attempt in 1 2 3 4 5; do
  sudo apt-get update -q && sudo apt-get install -y -q "$@" && exit 0
  echo "apt attempt $attempt failed for: $*" >&2
  sleep $((attempt * 20))
done
exit 1
