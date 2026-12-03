BEGIN { FS=","; OFS="," }
NR == 1 { next }
{
    key = $1 SUBSEP $2
    if (!(key in count)) order[++groups] = key
    # Welford's algorithm: sample variance without subtracting large squares.
    count[key]++
    delta = $4 - mean[key]
    mean[key] += delta / count[key]
    m2[key] += delta * ($4 - mean[key])
}
END {
    baseline = mean["seq" SUBSEP 1]
    if (baseline <= 0) { print "Missing positive sequential baseline" > "/dev/stderr"; exit 1 }
    print "variant,threads,runs,mean_seconds,stddev_seconds,speedup,efficiency"
    for (i=1; i<=groups; i++) {
        key = order[i]
        split(key, parts, SUBSEP)
        if (count[key] < 5 || mean[key] <= 0) {
            print "Each configuration requires at least five positive measurements" > "/dev/stderr"
            exit 1
        }
        variance = m2[key] / (count[key]-1)
        if (variance < 0) variance = 0
        speedup = baseline / mean[key]
        printf "%s,%d,%d,%.9f,%.9f,%.6f,%.6f\n", parts[1], parts[2], count[key],
            mean[key], sqrt(variance), speedup, speedup / parts[2]
    }
}
