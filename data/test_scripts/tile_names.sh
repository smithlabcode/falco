#!/usr/bin/env bash
# SPDX-License-Identifier: MIT

# Test that the tile module is reported only if every read name has a tile id

prog=./falco
outdir=tile_names_out

# write 30000 reads using the given awk expression to make each name from 'i'
make_fastq() {
    awk "BEGIN {
        for (i = 0; i < 30000; ++i)
            printf \"@%s\nACGTACGTAC\n+\nIIIIIIIIII\n\", ($1)
    }"
}

# check for success and for the expected number of tile modules
check() {
    local name=$1 expected=$2 names=$3 threads
    make_fastq "${names}" > ${outdir}/${name}.fq
    for threads in 1 4; do
        ${prog} -t ${threads} -o ${outdir} ${outdir}/${name}.fq || exit 1
        x=$(grep -c "Per tile sequence quality" ${outdir}/${name}/summary.txt)
        y=$(grep -c "Per tile sequence quality" \
                 ${outdir}/${name}/fastqc_data.txt)
        if [[ "${x}" != "${expected}" || "${y}" != "${expected}" ]]; then
            echo "${name}: expected ${expected} tile modules, not ${x} and ${y}"
            exit 1
        fi
    done
}

mkdir -p ${outdir}
check seven_fields 1 '"M:1:F:1:" 1101 + i % 2 ":5:" i'
check five_fields  1 '"M:1:" 1 + i % 2 ":5:" i'
check tile_zero    1 '"M:1:0:5:" i'
check no_colons    0 '"read" i'
check not_numeric  0 '"a:b:c:d:e:f:" i'
check text_suffix  0 '"M:1:F:1:1101x:5:" i'
check too_large    0 '"M:1:F:1:99999999999:5:" i'
check missing_late 0 'i < 20000 ? "M:1:F:1:1101:5:" i : "read" i'
# falco uses every 10th read for tiles, so 10 reads for each of 3000 tiles
check many_tiles   0 '"M:1:F:1:" int(i / 10) ":5:" i'
rm -r ${outdir}
