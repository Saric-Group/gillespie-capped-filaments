rule build_cgcfilaments:
    output:
        "build/cgcfilaments"
    log:
        "logs/build_cgcfilaments.log"
    threads: 4
    resources:
        mem_mb=4000
    conda:
        "../environment.yml"
    shell:
        "mkdir -p build; cd build; cmake ../lib/cmake > {log} 2>&1 && make -j {threads} >> {log} 2>&1"