# Build the solver. Reruns when a source file of lib/ or the input key definition changes (newer than the binary),
# so it also works in git worktrees and after pulls without tracking .git.
SOLVER_SOURCES = sorted(
    path for pattern in ("lib/**/*.cpp", "lib/**/*.h", "lib/**/*.in", "lib/**/CMakeLists.txt")
    for path in glob(pattern, recursive=True)
    if not path.startswith(("lib/build/", "lib/debug/"))
) + ["src/capped_filaments/input_keys.json"]

localrules: build_solver


rule build_solver:
    input:
        SOLVER_SOURCES
    output:
        binary=SOLVER,
        commit=SOLVER_COMMIT,
    params:
        build_dir=os.path.dirname(SOLVER) or ".",
        cmake_args=config.get("cmake_args", ""),
    log:
        "logs/build_solver.log"
    threads: 4
    conda:
        "../../environment.yml"
    shell:
        "(cmake -S lib/cmake -B {params.build_dir} {params.cmake_args}"
        " && cmake --build {params.build_dir} -j {threads}) > {log} 2>&1"
        # commit of the sources, with -dirty if lib/ or the key definition have uncommitted changes
        " && (c=$(git rev-parse HEAD 2>/dev/null || echo unknown);"
        " git diff --quiet HEAD -- lib src/capped_filaments/input_keys.json 2>/dev/null || c=$c-dirty;"
        " echo $c) > {output.commit}"
