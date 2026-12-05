# Gillespie Solver for Polymers

A (hopefully performant) implementation of a Gillespie Solver running on systems of capped filaments.

## Installation

Compile using `cmake`.
Build the executable `cgcfilaments` from the repository root by
```bash
mkdir build
cd build
cmake ../lib/cmake
cmake --build .
```
which places `cgcfilaments` in `build/`.
The Snakemake workflow (`workflow/`, rule `build_solver` builds it there) and `capped_filaments.optimize.CGCOptimizer` expect the binary at this location.

## Debugging

To create a debuggable version of the executable run 
```bash
mkdir lib/debug
cd lib/debug
cmake -DCMAKE_BUILD_TYPE=Debug ../cmake
cmake --build .
```

### Linux
In VSCode, create a `launch.json`
```json
{
    "version": "0.2.0",
    "configurations": [
    {
        "name": "(gdb) Debug Test",
        "type": "cppdbg",
        "request": "launch",
        "program": "${workspaceFolder}/lib/debug/TestInstantiator",
        "args": [],
        "stopAtEntry": false,
        "cwd": "${fileDirname}",
        "environment": [],
        "externalConsole": false,
        "MIMode": "gdb",
        "setupCommands": [
            {
                "description": "Enable pretty-printing for gdb",
                "text": "-enable-pretty-printing",
                "ignoreFailures": true
            },
            {
                "description": "Set Disassembly Flavor to Intel",
                "text": "-gdb-set disassembly-flavor intel",
                "ignoreFailures": true
            }
        ]
    },
        {
            "name": "(gdb) Debug Main",
            "type": "cppdbg",
            "request": "launch",
            "program": "${workspaceFolder}/lib/debug/cgcfilaments",
            "args": ["-in", "${workspaceFolder}/docs/examples/multi_filament_input.json"],
            "stopAtEntry": false,
            "cwd": "${fileDirname}",
            "environment": [],
            "externalConsole": false,
            "MIMode": "gdb",
            "setupCommands": [
                {
                    "description": "Enable pretty-printing for gdb",
                    "text": "-enable-pretty-printing",
                    "ignoreFailures": true
                },
                {
                    "description": "Set Disassembly Flavor to Intel",
                    "text": "-gdb-set disassembly-flavor intel",
                    "ignoreFailures": true
                }
            ]
        }

    ]
}
```
which enables debugging if gdb is installed.

### MacOS
In VSCode, create a `launch.json`
```JSON
{
    "version": "0.2.0",
    "configurations": [
        {
            "name": "(lldb) Debug Tests",
            "type": "cppdbg",
            "request": "launch",
            "program": "${workspaceFolder}/lib/debug/TestInstantiator",
            "args": [],
            "stopAtEntry": false,
            "cwd": "${fileDirname}",
            "environment": [],
            "externalConsole": false,
            "MIMode": "lldb"
        },
        {
            "name": "(lldb) Debug Main",
            "type": "cppdbg",
            "request": "launch",
            "program": "${workspaceFolder}/lib/debug/cgcfilaments",
            "args": ["-in", "${workspaceFolder}/docs/examples/multi_filament_input.json"],
            "stopAtEntry": false,
            "cwd": "${fileDirname}",
            "environment": [],
            "externalConsole": false,
            "MIMode": "lldb"
        }
    ]
}
which enables debugging if lldb is installed.
```