#!/bin/sh
# Build, test and install the working tree with whichever perl is first on PATH.
set -e
# Every path below is relative to the repo root, so run from there whatever the
# caller's directory.
cd "$(dirname "$0")"

# Regenerate the Makefile before cleaning with it.  A Makefile names the perl
# that wrote it, and lists that perl's Config.pm as a dependency of itself, so
# one copied from another machine (pushtotrillian.pl rsyncs the whole tree,
# build products included) makes every target, `clean` too, stop with "No rule
# to make target '/home/con/perl5/.../Config.pm', needed by 'Makefile'".  It is
# run even with no Makefile present, because the LikeR.c, LikeR.o and blib/
# copied alongside one are still stale.  Measured at 0.2 s.
perl Makefile.PL > /dev/null
make clean > /dev/null

# OPTIMIZE *replaces* perl's own $Config{optimize} (-O2 here) rather than adding
# to it, so passing bare -Wall built the whole module at -O0.  That cost 1.3x on
# sum/mean/min/max and 2x on cor: 1e6 NVs summed in 4.10ms at -O0 against 2.63ms
# at -O2, measured on perl-5.44.0.  Keep -O2 ahead of the warning flags.
perl Makefile.PL OPTIMIZE='-O2 -Wall'
make
make test
make install
