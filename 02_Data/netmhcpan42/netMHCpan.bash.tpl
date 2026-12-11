#!/bin/bash
NMHOME="$(cd "$(dirname "$0")" && pwd)"
export NMHOME
export TMPDIR=${TMPDIR:-/tmp}
export UNIX=$(uname -s) AR=$(uname -m)
export NETMHCpan="$NMHOME/${UNIX}_${AR}"
export DTUIBSWWW=www
export NetMHCpanWWWPATH=/services/NetMHCpan/tmp/
export NetMHCpanWWWDIR=/usr/opt/www/pub/CBS/services/NetMHCpan/tmp
exec "$NETMHCpan/bin/__BIN__" "$@"
