#!/bin/bash
# Gather the results of all finished runs into one CSV on standard output.
# Usage: collect.sh > results.csv        (send results.csv back, plus logs/*.log if asked)
source "$(dirname "$0")/config.sh"
cd "$BENCH_DIR/logs" || exit 1
echo "tag,bin,nodes,mode,input,fast,rep,rc,job,wall_s,process_s,map_phase_s,reads,reads_per_s,reader_read_s,reader_wait_s,idle_s_sum,outwait_s_sum,write_s_sum,spilled_GB,max_rss_GB,elapsed,sam_bytes,md5"
for meta in *.log.meta; do
    log=${meta%.meta}
    get() { sed -n "s/^$1=//p" "$meta" | tail -1; }
    tag=$(sed -n 's/^tag=\([^ ]*\).*/\1/p' "$meta"); job=$(sed -n 's/.* job=\([0-9]*\).*/\1/p' "$meta")
    IFS=_ read -r bin n mode input fast rep <<< "$tag"
    start=$(get start); end=$(get end); rc=$(get rc)
    wall=$(awk -v a="$start" -v b="${end:-0}" 'BEGIN{printf "%.1f", (b > a) ? b - a : 0}')
    process=$(sed -n 's/.*PROCESS() (Total compute time + (read + SAM) IO time) : //p' "$log" | tail -1)
    if [ "$bin" = mpi ]; then
        mapphase=$(sed -n 's/.*mapping phase: \([0-9.]*\) s wall.*/\1/p' "$log")
        reads=$(sed -n 's/.*mapping phase: .* s wall, \([0-9]*\) reads.*/\1/p' "$log")
        rread=$(sed -n 's/.*reader on rank 0: \([0-9.]*\) s reading.*/\1/p' "$log")
        rwait=$(sed -n 's/.*reader on rank 0: .* reading, \([0-9.]*\) s waiting.*/\1/p' "$log")
        sums=$(awk '/\[bwa-mem2-mpi\] +[0-9]+ +[0-9]+ +[0-9]+ /{i += $6; o += $7; w += $8; s += $10} END{printf "%.1f,%.1f,%.1f,%.3f", i, o, w, s}' "$log")
    else
        mapphase=$process
        reads=$(awk '/Processed [0-9]+ reads/{for (i = 1; i <= NF; i++) if ($i == "Processed") s += $(i+1)} END{printf "%d", s}' "$log")
        rread=$(sed -n 's/.*Reading IO time (reads) avg: \([0-9.]*\),.*/\1/p' "$log"); rwait=; sums=",,,"
    fi
    rps=$(awk -v r="${reads:-0}" -v t="${mapphase:-0}" 'BEGIN{printf "%.0f", (t > 0) ? r / t : 0}')
    rss=$(sacct -j "$job" -n -P -o MaxRSS 2> /dev/null | awk '{v = $1; u = substr(v, length(v)); v += 0; if (u == "K") v /= 1048576; else if (u == "M") v /= 1024; else if (u == "T") v *= 1024; if (v > m) m = v} END{printf "%.1f", m}')
    elapsed=$(sacct -j "$job" -n -P -X -o Elapsed 2> /dev/null | head -1)
    echo "$tag,$bin,${n#n},$mode,$input,${fast#fast},${rep#rep},$rc,$job,$wall,$process,$mapphase,$reads,$rps,$rread,$rwait,$sums,$rss,$elapsed,$(get sam_bytes),$(get md5)"
done
