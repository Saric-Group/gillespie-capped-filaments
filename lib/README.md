# Gillespie Solver for Polymers

A (hopefully performant) implementation of a Gillespie Solver running on systems of capped filaments.

## Installation

Currently a test script compiles via `clang++ -Wall -Wextra -Wpedantic -std=c++14 -stdlib=libc++ gillespie_solver.cpp gillespie_states.cpp rate_calculators.cpp reactions.cpp main.cpp -o test.o` when in `lib/gillespie_solver`.
Additionally `cmake` now works as well.
Build the executable `cgcfilaments` by
```bash
mkdir lib/build
cd lib/build
cmake ../cmake
```
which places `cgcfilaments` in `lib/build`.

## Debugging

To create a debuggable version of the executable run 
```bash
mkdir lib/debug
cd lib/debug
cmake -DCMAKE_BUILD_TYPE=Debug ../cmake
```

In VSCode, create a `launch.json`
```json
{
    "version": "0.2.0",
    "configurations": [
        {
            "name": "Debug",
            "type": "gdb",
            "request": "launch",
            "program": "${workspaceRoot}/lib/debug/cgcfilaments",
            "cwd": "${workspaceRoot}",
        }

    ]
}
```
which may enable debugging if gdb is installed.