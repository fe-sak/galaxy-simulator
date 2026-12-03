# Compare every numeric field with absolute and relative tolerances.
BEGIN { if (atol == "") atol = 1e-12; if (rtol == "") rtol = 1e-12 }
function abs(value) { return value < 0 ? -value : value }
function numeric(value) {
    return value ~ /^[+-]?([0-9]+([.][0-9]*)?|[.][0-9]+)([eE][+-]?[0-9]+)?$/
}
NR == FNR {
    fields[FNR] = NF
    for (i = 1; i <= NF; i++) reference[FNR, i] = $i
    rows = FNR
    next
}
{
    compared = FNR
    if (NF != fields[FNR]) { failed = 1; next }
    for (i = 1; i <= NF; i++) {
        a = reference[FNR, i]; b = $i
        if (!numeric(a) || !numeric(b) || abs(a-b) > atol + rtol * abs(a)) {
            printf "Mismatch at row %d, field %d: %s vs %s\n", FNR, i, a, b > "/dev/stderr"
            failed = 1
            exit 1
        }
    }
}
END { if (compared != rows) failed = 1; exit failed ? 1 : 0 }
