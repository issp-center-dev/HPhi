#!/bin/sh

if [ "$#" -ne 1 ]; then
    echo "Usage: wout2geom.sh FILE.wout" >&2
    exit 1
fi

LC_ALL=C awk -v source="$1" '
function fail(message) {
    print source ": " message > "/dev/stderr"
    failed = 1
    exit 1
}
BEGIN {
    number = "^[+-]?([0-9]+([.][0-9]*)?|[.][0-9]+)([eE][+-]?[0-9]+)?$"
    two_pi = 6.2831853071795864769
}
$1 ~ /^[ab]_[123]$/ {
    for (i = 1; i <= 3; i++) {
        if ($(i+1) !~ number) fail("invalid lattice vector " $1)
        vector[$1, i] = $(i+1)
    }
}
$2 == "Number" && $3 == "of" && $4 == "Wannier" && $5 == "Functions" {
    if ($7 !~ /^[1-9][0-9]*$/) fail("invalid number of Wannier functions")
    nwan = $7
}
$1 == "Final" && $2 == "State" {
    final = 1
    count = 0
}
final && $1 == "WF" && $2 == "centre" && $3 == "and" && $4 == "spread" {
    gsub(/[(),]/, " ")
    count++
    if ($5 != count) fail("unexpected Wannier centre index")
    for (i = 1; i <= 3; i++) {
        if ($(i+5) !~ number) fail("invalid coordinates for Wannier centre " count)
        centre[count, i] = $(i+5)
    }
    if (count == nwan) final = 0
}
END {
    if (failed) exit 1
    for (i = 1; i <= 3; i++) {
        if (!(("a_" i, 1) in vector)) fail("missing lattice vector a_" i)
        if (!(("b_" i, 1) in vector)) fail("missing reciprocal lattice vector b_" i)
    }
    if (!nwan || count != nwan) fail("incomplete Wannier centres in Final State")
    for (i = 1; i <= 3; i++)
        print vector["a_" i, 1], vector["a_" i, 2], vector["a_" i, 3]
    print nwan
    for (w = 1; w <= nwan; w++) {
        printf "%d", w - 1
        for (i = 1; i <= 3; i++) {
            dot = 0
            for (j = 1; j <= 3; j++) dot += centre[w, j] * vector["b_" i, j]
            printf " %.6f", dot / two_pi
        }
        printf "\n"
    }
}' < "$1"
