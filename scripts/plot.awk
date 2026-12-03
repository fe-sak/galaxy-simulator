# Standalone SVG plots from summary.csv; only POSIX awk is required.
BEGIN { FS=","; width=900; height=210; left=110; maxp=1 }
NR == 1 { next }
$1 == "seq" { baseline=$4 }
$1 == "omp" {
    n++; p[n]=$2; seconds[n]=$4; deviation[n]=$5; speed[n]=$6; efficiency[n]=$7
    if ($2>maxp) maxp=$2
    if ($4+$5>maxtime) maxtime=$4+$5
    if ($6>maxspeed) maxspeed=$6
    if ($7>maxeff) maxeff=$7
}
function px(threads) { return left+(maxp==1 ? width/2 : (threads-1)*width/(maxp-1)) }
function py(value) { return top+height-value*height/maximum }
function line(x1,y1,x2,y2,color,dash) {
    printf "<line x1=\"%.2f\" y1=\"%.2f\" x2=\"%.2f\" y2=\"%.2f\" stroke=\"%s\" stroke-dasharray=\"%s\"/>\n", x1,y1,x2,y2,color,dash
}
END {
    if (!n || baseline<=0) { print "Missing sequential or OpenMP summary" > "/dev/stderr"; exit 1 }
    print "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"1100\" height=\"990\" viewBox=\"0 0 1100 990\">"
    print "<rect width=\"1100\" height=\"990\" fill=\"white\"/>"
    print "<g font-family=\"sans-serif\" font-size=\"14\" fill=\"#222\">"
    for (panel=1; panel<=3; panel++) {
        top=65+(panel-1)*320
        if (panel==1) { title="Wall time (seconds; mean +/- sample standard deviation)"; maximum=maxtime>baseline?maxtime:baseline }
        if (panel==2) { title="Speedup relative to sequential baseline"; maximum=maxspeed>maxp?maxspeed:maxp }
        if (panel==3) { title="Efficiency (speedup / threads)"; maximum=maxeff>1?maxeff:1 }
        maximum*=1.1
        printf "<text x=\"110\" y=\"%d\" font-size=\"18\">%s</text>\n", top-25,title
        for (tick=0; tick<=4; tick++) {
            value=maximum*tick/4
            line(left,py(value),left+width,py(value),"#ddd","none")
            printf "<text x=\"95\" y=\"%.2f\" text-anchor=\"end\">%.3g</text>\n", py(value)+5,value
        }
        line(left,top,left,top+height,"#555","none")
        if (panel==1) line(left,py(baseline),left+width,py(baseline),"#777","6 4")
        if (panel==2) line(px(1),py(1),px(maxp),py(maxp),"#777","6 4")
        if (panel==3) line(left,py(1),left+width,py(1),"#777","6 4")
        # Draw segments in thread order even if configurations were measured in another order.
        previous=0
        for (rank=1; rank<=n; rank++) {
            chosen=0
            for (i=1; i<=n; i++)
                if (!used[panel,i] && (!chosen || p[i]<p[chosen])) chosen=i
            used[panel,chosen]=1; i=chosen
            value=panel==1?seconds[i]:(panel==2?speed[i]:efficiency[i])
            x=px(p[i]); y=py(value)
            if (previous) line(lastx,lasty,x,y,"#1769aa","none")
            if (panel==1) {
                low=seconds[i]-deviation[i]; if (low<0) low=0
                line(x,py(low),x,py(seconds[i]+deviation[i]),"#1769aa","none")
                line(x-5,py(low),x+5,py(low),"#1769aa","none")
                line(x-5,py(seconds[i]+deviation[i]),x+5,py(seconds[i]+deviation[i]),"#1769aa","none")
            }
            printf "<circle cx=\"%.2f\" cy=\"%.2f\" r=\"4\" fill=\"#1769aa\"/>\n",x,y
            printf "<text x=\"%.2f\" y=\"%d\" text-anchor=\"middle\">%d</text>\n",x,top+height+22,p[i]
            previous=1; lastx=x; lasty=y
        }
        printf "<text x=\"560\" y=\"%d\" text-anchor=\"middle\">Threads</text>\n",top+height+45
        printf "<text x=\"110\" y=\"%d\" font-size=\"12\">Blue: OpenMP. Dashed: %s.</text>\n",top+height+65,panel==1?"sequential time":"ideal scaling"
    }
    print "</g></svg>"
}
