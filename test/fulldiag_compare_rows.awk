# Compare the leading columns of FullDiag output with the supplied reference.
# Usage: awk -v header=1 -f fulldiag_compare_rows.awk reference output
function numeric(value) {
    return value ~ /^[-+]?([0-9]+([.][0-9]*)?|[.][0-9]+)([eE][-+]?[0-9]+)?$/
}
FILENAME == ARGV[1] {
    if (FNR == 1) columns = NF
    if (!NF || NF != columns) failed = 1
    for (i = 1; i <= NF; ++i) reference[FNR, i] = $i
    rows = FNR
    next
}
FNR > header && FNR <= header + rows {
    ++seen
    for (i = 1; i <= columns; ++i) {
        expected = reference[seen, i]
        delta = $i - expected
        if (!numeric($i) || !numeric(expected) || delta >= 1e-6 || delta <= -1e-6) {
            print FILENAME, "row", FNR, "column", i, "expected", expected, "got", $i
            failed = 1
        }
    }
}
END {
    if (!rows || seen != rows) {
        print "Expected", rows, "data rows, found", seen + 0
        failed = 1
    }
    exit failed != 0
}
