import os
from glob import glob

# building cgcfilaments binary
def git_head_tracking_files(wildcards):
    # Track files whose mtimes change when HEAD is updated by pull/checkout.
    candidates = [".git/HEAD", ".git/packed-refs"] + glob(".git/refs/heads/*")
    return [p for p in candidates if os.path.exists(p)]


rule current_head_commit:
    input:
        git_head_tracking_files
    output:
        "build/current_head_commit.txt"
    shell:
        "mkdir -p build; git rev-parse HEAD > {output}"


rule build_cgcfilaments:
    input:
        "build/current_head_commit.txt"
    output:
        binary="build/cgcfilaments",
        commit="build/cgcfilaments.commit"
    log:
        "logs/build_cgcfilaments.log"
    threads: 4
    resources:
        mem_mb=4000
    conda:
        "environment.yml"
    shell:
        "mkdir -p build; cd build; cmake ../lib/cmake > ../{log} 2>&1 && make -j {threads} >> ../{log} 2>&1 && cp ../{input} ../{output.commit}"