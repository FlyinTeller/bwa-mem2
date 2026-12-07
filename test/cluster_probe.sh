#!/bin/bash
# Read-only probe of a cluster login node for the bwa-mem2 MPI work.
#
# It only runs query commands (module avail/show, sinfo, scontrol show, df,
# ompi_info, compiler --version, ...). It loads modules only inside
# subshells, submits no jobs, and writes exactly one file: the report, in the
# directory it is started from.
#
# Usage:   bash cluster_probe.sh
# Output:  ./cluster_probe_<hostname>.txt   (send this file back)

OUT="cluster_probe_$(hostname -s).txt"
exec > "$OUT" 2>&1

sec() { printf '\n===== %s =====\n' "$*"; }
run() { printf '\n$ %s\n' "$*"; timeout 60 bash -c "$*" 2>&1 | head -n "${LINES_MAX:-200}"; }

# make `module` available in this non-interactive shell
if ! type module >/dev/null 2>&1; then
    for f in /etc/profile.d/lmod.sh /etc/profile.d/modules.sh /etc/profile.d/z00_lmod.sh \
             /usr/share/lmod/lmod/init/bash /usr/share/Modules/init/bash; do
        [ -r "$f" ] && . "$f" && break
    done
fi
export -f module 2>/dev/null
export -f ml 2>/dev/null

sec "host and OS"
run "date; hostname -f; cat /etc/os-release | head -6; uname -r"
run "ldd --version | head -1"

sec "CPU of this login node"
run "lscpu | grep -E 'Model name|Socket|Core|Thread|^CPU\(s\)|NUMA node\(s\)'"
run "grep -m1 flags /proc/cpuinfo | tr ' ' '\n' | grep -E '^(sse4_1|sse4_2|avx|avx2|avx512f|avx512bw|avx512vl)$' | tr '\n' ' '"
run "free -g | head -2"

sec "system compiler and tools"
run "gcc --version | head -1; g++ --version | head -1; make --version | head -1; cmake --version | head -1"
run "ls /usr/include/zlib.h; rpm -q zlib-devel zlib-ng-compat-devel 2>&1"
run "which git python3 pigz samtools bwa bwa-mem2 2>&1"

sec "module system"
run "module --version 2>&1 | head -3"
run "module list 2>&1"
run "echo MODULEPATH=\$MODULEPATH | tr ':' '\n'"
LINES_MAX=400 run "module -t avail 2>&1 | grep -i -E '^(gcc|openmpi|intel-oneapi-mpi|zlib|zlib-ng|samtools|bwa|bwa-mem2|pigz|spack)[/-]|:$'"
run "module -t spider gcc 2>&1 | head -40"
run "module -t spider openmpi 2>&1 | head -40"
run "module -t spider bwa-mem2 2>&1 | head -20; module -t spider bwa 2>&1 | head -20; module -t spider samtools 2>&1 | head -20"

probe_stack() {  # $1 = gcc version, $2 = openmpi version
    sec "tool stack: gcc/$1 + openmpi/$2"
    (
        module purge >/dev/null 2>&1
        # no pipe here: a pipe would run "module load" in a subshell and lose its effect
        echo "\$ module load gcc/$1";      module load "gcc/$1" 2>&1
        echo "\$ module load openmpi/$2";  module load "openmpi/$2" 2>&1
        module list 2>&1
        run "which gcc g++ mpicc mpicxx mpirun mpiexec srun 2>&1"
        run "g++ --version | head -1"
        run "mpicxx --version | head -1; mpicxx -show"
        run "mpirun --version | head -2"
        run "ompi_info | grep -E 'Open MPI:|Prefix:|Configure command line|Thread support|C\+\+ bindings|MPI extensions'"
        run "ompi_info | grep -E 'MCA (pml|btl|mtl|osc|io|fs|schizo|prte|plm|ras|pmix):' | awk '{print \$1, \$2, \$3}' | tr '\n' ';'"
        run "ompi_info --param pml all --level 2 2>/dev/null | head -10"
        run "echo 'int main(){return 0;}' | mpicxx -x c++ - -lz -o /dev/null && echo 'mpicxx + zlib link: OK' || echo 'mpicxx + zlib link: FAILED'"
        run "module show openmpi/$2 2>&1 | head -40"
        run "module show gcc/$1 2>&1 | head -25"
    )
}
probe_stack 14.2.0 5.0.6
probe_stack 15.3.0 5.0.10
probe_stack 13.5.0 5.0.10

sec "Slurm: partitions and nodes"
run "sinfo --version"
LINES_MAX=300 run "sinfo -o '%20P %5a %12l %6D %5c %8z %10m %10d %30f %15G' | sort -u"
LINES_MAX=300 run "sinfo -N -h -o '%P|%c|%z|%m|%d|%f' | sort | uniq -c | sort -rn"
run "scontrol show config | grep -i -E '^(MpiDefault|TaskPlugin|TaskPluginParam|SelectType|SelectTypeParameters|TmpFS|JobContainerType|ProctrackType|LaunchParameters|MaxJobCount|DefMemPerCPU|SlurmctldParameters)'"
run "srun --mpi=list 2>&1"
run "sacctmgr -n -p show qos format=name,maxwall,maxtrespu 2>&1 | head -40"
run "sacctmgr -n -p show assoc user=\$USER format=account,partition,qos 2>&1 | head -20"
run "scontrol show node \$(sinfo -h -N -o '%N %c' | sort -k2 -n | tail -1 | cut -d' ' -f1) 2>&1 | head -25"

sec "storage: central and fast locations"
run "echo HOME=\$HOME; echo TMPDIR=\$TMPDIR; echo WORK=\$WORK; echo SCRATCH=\$SCRATCH; echo PROJECT=\$PROJECT; env | grep -i -E '^(TMP|.*SCRATCH|.*WORK|.*PROJECT|LOCAL_TMP|SHARED_TMP|.*_DIR)=' | grep -v -i -E 'module|lmod|spack|ssh|xdg' | sort"
run "df -hT \$HOME /tmp /dev/shm /scratch* /mnt/* /local* /user* /projects* 2>/dev/null | sort -u"
run "ws_list 2>&1 | head -30; ws_list -l 2>&1 | head -20; ws_allocate --help 2>&1 | head -30"
run "echo LOCAL_TMPDIR=\$LOCAL_TMPDIR SHARED_TMPDIR=\$SHARED_TMPDIR; ls -ld /local /local/* 2>&1 | head"
run "mount | grep -E 'lustre|gpfs|beegfs|nfs|ceph|wekafs|vast' | awk '{print \$1, \$3, \$5}' | sort -u | head -40"
run "lfs df -h 2>/dev/null | tail -8"
run "type show-quota 2>/dev/null && show-quota 2>&1 | head -40"

sec "interconnect (as visible from this node)"
run "ls /sys/class/infiniband 2>/dev/null; cat /sys/class/infiniband/*/ports/*/rate 2>/dev/null | sort | uniq -c"
run "ibstat 2>/dev/null | grep -E 'CA type|Rate|Link layer|State' | sort | uniq -c"
run "opainfo 2>/dev/null | head -5"
run "ip -br link | grep -v -E '^lo ' | head -20"
run "ucx_info -v 2>/dev/null | head -3"

sec "done"
echo "report written to $OUT"
exec >/dev/tty 2>&1 || true
echo "report written to $(pwd)/$OUT"
