#!/usr/bin/env bash
# SPDX-License-Identifier: MIT

# Test that -m sets the input buffer size for data from stdin

prog=./falco
infile=test_data/fastq_bgzip_1.fq.gz
outdir=fastq_stdin_buffer_size_out
if [[ -e "${infile}" ]]; then
    mkdir -p ${outdir}
    line=$(gunzip -c ${infile} | \
               ${prog} -v -m 64M -o ${outdir} --stdin fq stdin_buffer_size | \
               grep "input memory buffer size:")
    rm -r ${outdir}
    if [[ "${line}" != "input memory buffer size: 64MB" ]]; then
        echo "${line}"
        exit 1
    fi
else
    echo "${infile} not found; skipping remaining tests";
    exit 77;
fi
