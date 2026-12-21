#!/bin/bash

set -eo pipefail

if [ "${RUNNER_OS}" = "Linux" ]; then
    yum install -y zip
    export CFLAGS="${CFLAGS} -std=gnu17"
fi

# Dynamically locate vcpkg inside or outside the mapped repo root
if [ -d "./vcpkg" ]; then
    VCPKG_PATH="./vcpkg"
elif [ -d "../vcpkg" ]; then
    VCPKG_PATH="../vcpkg"
else
    echo "ERROR: vcpkg directory not found!"
    exit 1
fi

echo "Found vcpkg at: $VCPKG_PATH"
echo "Host Triplet to build: $VCPKG_HOST_TRIPLET"

"$VCPKG_PATH/bootstrap-vcpkg.sh"

if ! "$VCPKG_PATH/vcpkg" install --host-triplet="$VCPKG_HOST_TRIPLET" --x-manifest-root=.; then
    echo "=== vcpkg install failed; dumping build logs ==="
    for log in "$VCPKG_PATH"/buildtrees/*/*-out.log; do
        if [ -f "$log" ]; then
            echo "--- $log ---"
            tail -n 60 "$log"
        fi
    done
    exit 1
fi

pip install pybind11==3.0.0 --target=./pybind11
