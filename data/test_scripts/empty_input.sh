#!/usr/bin/env bash
# SPDX-License-Identifier: MIT

# Test that input without reads gives a report with zero reads, as in FastQC

prog=./falco
outdir=empty_input_out

expected="PASS	Basic Statistics
PASS	Per base sequence content
PASS	Per sequence GC content
PASS	Per base N content
PASS	Sequence Length Distribution
PASS	Sequence Duplication Levels
PASS	Overrepresented sequences
WARN	Adapter Content"

check() {
    local name=$1
    if [[ "$(cut -f 1,2 ${outdir}/${name}/summary.txt)" != "${expected}" ]] ||
       ! grep -q "^Total Sequences	0$" ${outdir}/${name}/fastqc_data.txt ||
       ! grep -q "^#Total Deduplicated Percentage	100" \
         ${outdir}/${name}/fastqc_data.txt ||
       grep -q -w -i "nan\|inf" ${outdir}/${name}/fastqc_data.txt ||
       [[ ! -s ${outdir}/${name}/fastqc_report.html ]]; then
        echo "${name}: unexpected report"
        exit 1
    fi
}

mkdir -p ${outdir}
: > ${outdir}/plain.fq
gzip -c < /dev/null > ${outdir}/gzip.fq.gz
bgzf_eof='\x1f\x8b\x08\x04\x00\x00\x00\x00\x00\xff\x06\x00\x42\x43\x02\x00'
bgzf_eof+='\x1b\x00\x03\x00\x00\x00\x00\x00\x00\x00\x00\x00'
printf "${bgzf_eof}" > ${outdir}/bgzf.fq.gz
printf '@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:1000\n' > ${outdir}/header_only.sam

for args in "-t 1" "-t 4" "--groups --orig-gc" "--orig-dups" "--preseq"; do
    for infile in plain.fq gzip.fq.gz bgzf.fq.gz header_only.sam; do
        ${prog} ${args} -o ${outdir} ${outdir}/${infile} || exit 1
        check ${infile%%.*}
    done
done

${prog} -o ${outdir} --stdin fq from_stdin < /dev/null || exit 1
check from_stdin

# as in FastQC, a file of 0 bytes is not valid gzip
: > ${outdir}/zero_bytes.fq.gz
if ${prog} -o ${outdir} ${outdir}/zero_bytes.fq.gz; then
    echo "zero_bytes: expected an error"
    exit 1
fi
rm -r ${outdir}
